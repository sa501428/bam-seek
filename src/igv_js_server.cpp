#include <bamseek/igv_js_server.hpp>

#include <QFile>
#include <QFileInfo>
#include <QHostAddress>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QTcpServer>
#include <QTcpSocket>
#include <QUuid>
#include <QUrlQuery>

#include <algorithm>

namespace bamseek {
namespace {

QByteArray response_headers(const int status, const QByteArray& reason, const QByteArray& type,
                            const qint64 length, const QByteArray& extra = {}) {
    return "HTTP/1.1 " + QByteArray::number(status) + ' ' + reason + "\r\n"
        + "Content-Type: " + type + "\r\n"
        + "Content-Length: " + QByteArray::number(length) + "\r\n"
        + "Accept-Ranges: bytes\r\n"
        + "Access-Control-Allow-Origin: *\r\n"
        + "Cache-Control: no-store\r\n"
        + extra + "Connection: close\r\n\r\n";
}

void send_text(QTcpSocket* socket, const int status, const QByteArray& reason,
               const QByteArray& type, const QByteArray& body) {
    socket->write(response_headers(status, reason, type, body.size()));
    socket->write(body);
    socket->disconnectFromHost();
}

QByteArray header_value(const QByteArray& request, const QByteArray& name) {
    const auto lines = request.split('\n');
    for (const auto& raw_line : lines) {
        const auto line = raw_line.trimmed();
        const auto separator = line.indexOf(':');
        if (separator > 0 && line.left(separator).compare(name, Qt::CaseInsensitive) == 0) {
            return line.mid(separator + 1).trimmed();
        }
    }
    return {};
}

QString endpoint_url(const QTcpServer* server, const QString& path) {
    return QString("http://127.0.0.1:%1%2").arg(server->serverPort()).arg(path);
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

IgvJsServer::IgvJsServer(QObject* parent) : QObject(parent), server_(new QTcpServer(this)) {
    connect(server_, &QTcpServer::newConnection, this, &IgvJsServer::accept_connections);
}

QUrl IgvJsServer::session_url(const QString& bam_path, const QString& index_path,
                              const VariantQuery& query, const QString& sample_name, const QString& genome) {
    if (!server_->isListening() && !server_->listen(QHostAddress("127.0.0.1"), 0)) return {};
    const auto token = QUuid::createUuid().toString(QUuid::WithoutBraces);
    while (sessions_.size() >= 128) sessions_.erase(sessions_.begin());
    sessions_.insert(token, {bam_path, index_path, query, sample_name, genome});
    return QUrl(endpoint_url(server_, "/session/" + token));
}

QString IgvJsServer::error_string() const { return server_->errorString(); }

void IgvJsServer::accept_connections() {
    while (server_->hasPendingConnections()) {
        auto* socket = server_->nextPendingConnection();
        connect(socket, &QTcpSocket::readyRead, socket, [this, socket] {
            auto request = socket->property("igv-request").toByteArray() + socket->readAll();
            if (request.size() > 64 * 1024) {
                send_text(socket, 431, "Request Header Fields Too Large", "text/plain; charset=utf-8", "Request too large\n");
                return;
            }
            if (!request.contains("\r\n\r\n") && !request.contains("\n\n")) {
                socket->setProperty("igv-request", request);
                return;
            }
            socket->setProperty("igv-request", QByteArray{});
            process_request(socket, request);
        });
        connect(socket, &QTcpSocket::disconnected, socket, &QObject::deleteLater);
    }
}

void IgvJsServer::process_request(QTcpSocket* socket, const QByteArray& request) {
    const auto first_line = request.left(request.indexOf('\n')).trimmed().split(' ');
    if (first_line.size() < 2 || (first_line[0] != "GET" && first_line[0] != "HEAD")) {
        send_text(socket, 405, "Method Not Allowed", "text/plain; charset=utf-8", "GET and HEAD only\n");
        return;
    }
    const bool head_only = first_line[0] == "HEAD";
    const auto path = QUrl::fromEncoded(first_line[1]).path();
    const auto parts = path.split('/', Qt::SkipEmptyParts);
    if (parts.size() == 2 && parts[0] == "session" && sessions_.contains(parts[1])) {
        if (head_only) {
            send_text(socket, 200, "OK", "text/html; charset=utf-8", {});
        } else {
            serve_session(socket, parts[1], sessions_[parts[1]]);
        }
        return;
    }
    if (parts.size() == 3 && parts[0] == "data" && sessions_.contains(parts[1])) {
        const auto& session = sessions_[parts[1]];
        const auto file_path = parts[2] == "bam" ? session.bam_path
            : parts[2] == "index" ? session.index_path : QString{};
        if (!file_path.isEmpty() && !file_path.startsWith("https://")) {
            serve_file(socket, file_path, header_value(request, "Range"), head_only);
            return;
        }
    }
    send_text(socket, 404, "Not Found", "text/plain; charset=utf-8", "Not found\n");
}

void IgvJsServer::serve_session(QTcpSocket* socket, const QString& token, const Session& session) {
    const bool local_bam = !session.bam_path.startsWith("https://");
    const auto bam_url = local_bam ? endpoint_url(server_, "/data/" + token + "/bam") : session.bam_path;
    QString index_url;
    if (!session.index_path.isEmpty()) {
        index_url = local_bam ? endpoint_url(server_, "/data/" + token + "/index") : session.index_path;
    }

    const auto position = session.query.position + 1;
    const auto locus_start = std::max<std::int64_t>(1, position - 50);
    const auto locus_end = position + std::max<std::int64_t>(50, static_cast<std::int64_t>(session.query.reference.size()) + 25);
    QJsonObject track{{"name", session.sample_name}, {"type", "alignment"}, {"format", "bam"},
        {"url", bam_url}, {"showCoverage", true}, {"showAlignments", true}, {"colorBy", "firstOfPairStrand"},
        {"showSoftClips", true}, {"showMismatches", true}, {"downsample", false},
        {"samplingWindowSize", 1}, {"samplingDepth", 1000000000}, {"maxRows", 1000000},
        {"displayMode", "EXPANDED"},
        {"filter", QJsonObject{{"duplicates", true}, {"vendorFailed", true}, {"secondary", false},
                               {"supplementary", false}, {"mq", 0}}},
        {"sort", QJsonObject{{"chr", QString::fromStdString(session.query.contig)},
                              {"position", position}, {"option", "BASE"}, {"direction", "ASC"}}}};
    if (!index_url.isEmpty()) track.insert("indexURL", index_url);
    const QJsonObject options{{"genome", session.genome}, {"locus", QString("%1:%2-%3")
        .arg(QString::fromStdString(session.query.contig)).arg(locus_start).arg(locus_end)},
        {"showNavigation", true}, {"showRuler", true}, {"showCenterGuide", true},
        {"tracks", QJsonArray{track}}};
    const auto json = QJsonDocument(options).toJson(QJsonDocument::Compact);
    const auto title = session.sample_name.toHtmlEscaped().toUtf8();
    const QByteArray body = "<!doctype html><html><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">"
        "<title>BAM Seek · " + title + "</title><style>body{margin:0;background:#f5f7fb;color:#172033;font-family:-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif}"
        "header{padding:18px 24px 10px}h1{font-size:18px;margin:0 0 5px}.meta{color:#667085;font-size:13px}#igv{margin:8px 18px 24px;background:white;border:1px solid #d9e0ea;border-radius:12px;padding:8px;min-height:480px}"
        "#error{display:none;margin:16px 24px;padding:12px;background:#fff1f2;color:#9f1239;border-radius:8px}</style>"
        "<script src=\"https://cdn.jsdelivr.net/npm/igv@3.0.2/dist/igv.min.js\"></script></head><body><header><h1>" + title
        + "</h1><div class=\"meta\">" + QString::fromStdString(session.query.contig).toHtmlEscaped().toUtf8() + ':'
        + QByteArray::number(position) + " · first-of-pair strand coloring · sorted by variant base</div></header>"
        "<div id=\"error\"></div><div id=\"igv\"></div><script>const options=" + json
        + ";igv.createBrowser(document.getElementById('igv'),options).catch(e=>{const n=document.getElementById('error');n.style.display='block';n.textContent='Unable to load IGV view: '+e.message;});</script></body></html>";
    send_text(socket, 200, "OK", "text/html; charset=utf-8", body);
}

void IgvJsServer::serve_file(QTcpSocket* socket, const QString& path, const QByteArray& range_header, const bool head_only) {
    auto* file = new QFile(path, socket);
    file->setObjectName("igv-payload");
    if (!file->open(QIODevice::ReadOnly)) {
        send_text(socket, 404, "Not Found", "text/plain; charset=utf-8", "File unavailable\n");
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
