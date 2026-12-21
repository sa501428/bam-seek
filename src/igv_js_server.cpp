#include <bamseek/igv_js_server.hpp>

#include <QFile>
#include <QFileInfo>
#include <QHostAddress>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QPointer>
#include <QTcpServer>
#include <QTcpSocket>
#include <QUrlQuery>
#include <QUuid>

#include <algorithm>

namespace bamseek {
namespace {

constexpr qsizetype maximum_header_bytes = 64 * 1024;
constexpr qsizetype maximum_body_bytes = 1024 * 1024;

QByteArray response_headers(const int status, const QByteArray& reason, const QByteArray& type,
                            const qint64 length, const QByteArray& extra = {}) {
    return "HTTP/1.1 " + QByteArray::number(status) + ' ' + reason + "\r\n"
        + "Content-Type: " + type + "\r\n"
        + "Content-Length: " + QByteArray::number(length) + "\r\n"
        + "Accept-Ranges: bytes\r\n"
        + "Access-Control-Allow-Origin: *\r\n"
        + "Cache-Control: no-store\r\n"
        + "X-Content-Type-Options: nosniff\r\n"
        + extra + "Connection: close\r\n\r\n";
}

QByteArray reason_phrase(const int status) {
    switch (status) {
        case 200: return "OK";
        case 400: return "Bad Request";
        case 404: return "Not Found";
        case 405: return "Method Not Allowed";
        case 413: return "Payload Too Large";
        case 422: return "Unprocessable Entity";
        case 431: return "Request Header Fields Too Large";
        case 500: return "Internal Server Error";
        case 503: return "Service Unavailable";
        default: return "Status";
    }
}

void send_body(QTcpSocket* socket, const int status, const QByteArray& type, const QByteArray& body,
               const bool head_only = false) {
    socket->write(response_headers(status, reason_phrase(status), type, body.size()));
    if (!head_only) socket->write(body);
    socket->disconnectFromHost();
}

void send_text(QTcpSocket* socket, const int status, const QByteArray& body) {
    send_body(socket, status, "text/plain; charset=utf-8", body);
}

void send_json(QTcpSocket* socket, const int status, const QByteArray& json) {
    send_body(socket, status, "application/json; charset=utf-8", json);
}

QByteArray json_message(const QString& key, const QString& message) {
    return QJsonDocument(QJsonObject{{key, message}}).toJson(QJsonDocument::Compact);
}

QByteArray header_value(const QByteArray& head, const QByteArray& name) {
    const auto lines = head.split('\n');
    for (const auto& raw_line : lines) {
        const auto line = raw_line.trimmed();
        const auto separator = line.indexOf(':');
        if (separator > 0 && line.left(separator).trimmed().compare(name, Qt::CaseInsensitive) == 0) {
            return line.mid(separator + 1).trimmed();
        }
    }
    return {};
}

QByteArray content_type_for(const QString& path) {
    if (path.endsWith(".html")) return "text/html; charset=utf-8";
    if (path.endsWith(".js")) return "text/javascript; charset=utf-8";
    if (path.endsWith(".css")) return "text/css; charset=utf-8";
    if (path.endsWith(".svg")) return "image/svg+xml";
    if (path.endsWith(".json")) return "application/json; charset=utf-8";
    return "application/octet-stream";
}

void pump_file(QTcpSocket* socket) {
    auto* file = socket->findChild<QFile*>("igv-payload");
    if (file == nullptr) return;
    auto remaining = socket->property("igv-remaining").toLongLong();
    while (remaining > 0 && socket->bytesToWrite() < 2 * 1024 * 1024) {
        const auto chunk = file->read(std::min<qint64>(remaining, 1024 * 1024));
        if (chunk.isEmpty()) {
            remaining = 0;
            break;
        }
        socket->write(chunk);
        remaining -= chunk.size();
    }
    socket->setProperty("igv-remaining", remaining);
    if (remaining == 0 && socket->bytesToWrite() == 0) socket->disconnectFromHost();
}

}  // namespace

IgvJsServer::IgvJsServer(QObject* parent)
    : QObject(parent), server_(new QTcpServer(this)), token_(QUuid::createUuid().toString(QUuid::Id128)) {
    connect(server_, &QTcpServer::newConnection, this, &IgvJsServer::accept_connections);
}

bool IgvJsServer::ensure_listening() {
    return server_->isListening() || server_->listen(QHostAddress::LocalHost, 0);
}

QUrl IgvJsServer::viewer_url() {
    if (!ensure_listening()) return {};
    return QUrl(QString("http://127.0.0.1:%1/viewer/%2/").arg(server_->serverPort()).arg(token_));
}

QString IgvJsServer::error_string() const { return server_->errorString(); }

void IgvJsServer::set_viewer_state(const QList<ViewerBam>& bams, const QJsonObject& state) {
    bams_ = bams;
    state_ = state;
    ++state_version_;
}

QByteArray IgvJsServer::state_json() const {
    auto state = state_;
    QJsonArray bams;
    const auto base = QString("/viewer/%1/").arg(token_);
    for (qsizetype i = 0; i < bams_.size(); ++i) {
        const auto& bam = bams_[i];
        const bool remote = bam.path.startsWith("https://");
        QJsonObject entry{{"id", static_cast<int>(i)}, {"name", bam.name},
            {"role", bam.current ? "current" : "historical"}, {"source", remote ? "HTTPS" : "Local"},
            {"url", remote ? bam.path : base + "bam/" + QString::number(i)}};
        if (!remote && !bam.index_path.isEmpty()) {
            // The extension tells igv.js which index format to parse.
            entry.insert("indexURL", base + "index/" + QString::number(i)
                + (bam.index_path.endsWith(".csi", Qt::CaseInsensitive) ? ".csi" : ".bai"));
        }
        bams.append(entry);
    }
    state.insert("bams", bams);
    state.insert("version", state_version_);
    return QJsonDocument(state).toJson(QJsonDocument::Compact);
}

void IgvJsServer::accept_connections() {
    while (server_->hasPendingConnections()) {
        auto* socket = server_->nextPendingConnection();
        connect(socket, &QTcpSocket::readyRead, socket, [this, socket] {
            if (socket->property("igv-dispatched").toBool()) {
                (void)socket->readAll();
                return;
            }
            auto request = socket->property("igv-request").toByteArray() + socket->readAll();
            auto header_end = request.indexOf("\r\n\r\n");
            qsizetype separator_length = 4;
            if (header_end < 0) {
                header_end = request.indexOf("\n\n");
                separator_length = 2;
            }
            if (header_end < 0) {
                if (request.size() > maximum_header_bytes) {
                    socket->setProperty("igv-dispatched", true);
                    send_text(socket, 431, "Request too large\n");
                    return;
                }
                socket->setProperty("igv-request", request);
                return;
            }
            const auto head = request.left(header_end);
            const auto body_start = header_end + separator_length;
            bool length_ok = true;
            const auto length_header = header_value(head, "Content-Length");
            const auto content_length = length_header.isEmpty() ? 0 : length_header.toLongLong(&length_ok);
            if (!length_ok || content_length < 0 || content_length > maximum_body_bytes) {
                socket->setProperty("igv-dispatched", true);
                send_text(socket, 413, "Request body too large\n");
                return;
            }
            if (request.size() - body_start < content_length) {
                socket->setProperty("igv-request", request);
                return;
            }
            socket->setProperty("igv-request", QByteArray{});
            socket->setProperty("igv-dispatched", true);
            process_request(socket, head, request.mid(body_start, static_cast<qsizetype>(content_length)));
        });
        connect(socket, &QTcpSocket::disconnected, socket, &QObject::deleteLater);
    }
}

void IgvJsServer::process_request(QTcpSocket* socket, const QByteArray& head, const QByteArray& body) {
    const auto first_line = head.left(head.indexOf('\n')).trimmed().split(' ');
    if (first_line.size() < 2) {
        send_text(socket, 400, "Malformed request\n");
        return;
    }
    const auto method = first_line[0];
    if (method != "GET" && method != "HEAD" && method != "POST") {
        send_text(socket, 405, "GET, HEAD, and POST only\n");
        return;
    }
    const auto url = QUrl::fromEncoded(first_line[1]);
    const auto parts = url.path().split('/', Qt::SkipEmptyParts);
    if (parts.size() >= 2 && parts[0] == "viewer" && parts[1] == token_) {
        serve_viewer(socket, method, parts.mid(2), url, head, body);
        return;
    }
    send_text(socket, 404, "Not found\n");
}

void IgvJsServer::serve_viewer(QTcpSocket* socket, const QByteArray& method, const QStringList& parts,
                               const QUrl& url, const QByteArray& head, const QByteArray& body) {
    const bool head_only = method == "HEAD";
    const auto route = parts.value(0);

    if (route == "api") {
        const auto endpoint = parts.value(1);
        if (endpoint == "state" && method != "POST") {
            send_body(socket, 200, "application/json; charset=utf-8", state_json(), head_only);
            return;
        }
        if (endpoint == "version" && method != "POST") {
            send_body(socket, 200, "application/json; charset=utf-8",
                QJsonDocument(QJsonObject{{"version", state_version_}}).toJson(QJsonDocument::Compact), head_only);
            return;
        }
        if (endpoint == "counts" && method == "GET") {
            const QUrlQuery query(url);
            bool bam_ok = false;
            bool start_ok = false;
            bool end_ok = false;
            const auto bam = query.queryItemValue("bam").toInt(&bam_ok);
            const auto contig = query.queryItemValue("chr");
            const auto start = query.queryItemValue("start").toLongLong(&start_ok);
            const auto end = query.queryItemValue("end").toLongLong(&end_ok);
            if (!bam_ok || !start_ok || !end_ok || contig.isEmpty() || bam < 0 || bam >= bams_.size()
                || start < 0 || end <= start) {
                send_json(socket, 400, json_message("error", "Invalid base-count request."));
                return;
            }
            if (!base_count_provider_) {
                send_json(socket, 503, json_message("error", "Base counts are unavailable."));
                return;
            }
            QPointer<QTcpSocket> guarded(socket);
            base_count_provider_(bam, contig, start, end, [guarded](const int status, const QByteArray& json) {
                if (guarded && guarded->state() == QAbstractSocket::ConnectedState) send_json(guarded, status, json);
            });
            return;
        }
        if (endpoint == "variants" && method == "POST") {
            if (!header_value(head, "Content-Type").startsWith("application/json")) {
                send_json(socket, 400, json_message("error", "Expected a JSON body."));
                return;
            }
            const auto document = QJsonDocument::fromJson(body);
            const auto target = document.object().value("target").toString();
            const auto mode = document.object().value("mode").toString();
            const auto text = document.object().value("text").toString();
            if (!document.isObject() || (target != "current" && target != "historical")
                || (mode != "replace" && mode != "append") || text.trimmed().isEmpty()) {
                send_json(socket, 400, json_message("error",
                    "Expected a target of current or historical, a mode of replace or append, and variant text."));
                return;
            }
            if (!variant_handler_) {
                send_json(socket, 503, json_message("error", "Variant submission is unavailable."));
                return;
            }
            send_json(socket, 200, json_message("message", variant_handler_(target, mode, text)));
            return;
        }
        send_json(socket, method == "POST" ? 405 : 404, json_message("error", "Unknown viewer endpoint."));
        return;
    }

    if (method == "POST") {
        send_text(socket, 405, "POST is accepted only by viewer API endpoints\n");
        return;
    }

    if ((route == "bam" || route == "index") && parts.size() == 2) {
        bool id_ok = false;
        const auto id = parts[1].section('.', 0, 0).toInt(&id_ok);
        if (id_ok && id >= 0 && id < bams_.size() && !bams_[id].path.startsWith("https://")) {
            const auto path = route == "bam" ? bams_[id].path : bams_[id].index_path;
            if (!path.isEmpty()) {
                serve_file(socket, path, header_value(head, "Range"), head_only);
                return;
            }
        }
        send_text(socket, 404, "Not found\n");
        return;
    }

    serve_asset(socket, parts.isEmpty() ? QString("index.html") : parts.join('/'), head_only);
}

void IgvJsServer::serve_asset(QTcpSocket* socket, const QString& relative_path, const bool head_only) {
    if (relative_path.contains("..") || relative_path.contains('\\')) {
        send_text(socket, 404, "Not found\n");
        return;
    }
    QFile asset(":/viewer/" + relative_path);
    if (!asset.open(QIODevice::ReadOnly)) {
        send_text(socket, 404, "Not found\n");
        return;
    }
    send_body(socket, 200, content_type_for(relative_path), asset.readAll(), head_only);
}

void IgvJsServer::serve_file(QTcpSocket* socket, const QString& path, const QByteArray& range_header, const bool head_only) {
    auto* file = new QFile(path, socket);
    file->setObjectName("igv-payload");
    if (!file->open(QIODevice::ReadOnly)) {
        send_text(socket, 404, "File unavailable\n");
        return;
    }
    const auto size = file->size();
    qint64 start = 0;
    qint64 end = std::max<qint64>(0, size - 1);
    bool partial = false;
    if (range_header.startsWith("bytes=")) {
        const auto range = range_header.mid(6).split(',').front().split('-');
        bool start_ok = false;
        const auto requested_start = range.value(0).toLongLong(&start_ok);
        bool end_ok = false;
        const auto requested_end = range.value(1).toLongLong(&end_ok);
        if (!start_ok || requested_start < 0 || requested_start >= size) {
            socket->write(response_headers(416, "Range Not Satisfiable", "application/octet-stream", 0,
                "Content-Range: bytes */" + QByteArray::number(size) + "\r\n"));
            socket->disconnectFromHost();
            return;
        }
        start = requested_start;
        end = end_ok ? std::min(requested_end, size - 1) : size - 1;
        partial = true;
    }
    const auto length = size == 0 ? 0 : end - start + 1;
    const auto extra = partial ? "Content-Range: bytes " + QByteArray::number(start) + '-'
        + QByteArray::number(end) + '/' + QByteArray::number(size) + "\r\n" : QByteArray{};
    socket->write(response_headers(partial ? 206 : 200, partial ? "Partial Content" : "OK",
        "application/octet-stream", length, extra));
    if (head_only || length == 0) {
        socket->disconnectFromHost();
        return;
    }
    file->seek(start);
    socket->setProperty("igv-remaining", length);
    connect(socket, &QTcpSocket::bytesWritten, socket, [socket] { pump_file(socket); });
    pump_file(socket);
}

}  // namespace bamseek
