#include <bamseek/igv_js_server.hpp>

#include <QCoreApplication>
#include <QEventLoop>
#include <QFile>
#include <QJsonObject>
#include <QNetworkAccessManager>
#include <QNetworkReply>
#include <QNetworkRequest>
#include <QTemporaryDir>
#include <QTimer>

#include <cstdlib>
#include <iostream>

namespace {

struct ReplyData {
    QByteArray body;
    int status{};
    QByteArray content_range;
    QString error;
};

ReplyData get(QNetworkAccessManager& manager, QNetworkRequest request) {
    QEventLoop loop;
    auto* reply = manager.get(request);
    QTimer timer;
    timer.setSingleShot(true);
    QObject::connect(&timer, &QTimer::timeout, reply, &QNetworkReply::abort);
    QObject::connect(reply, &QNetworkReply::finished, &loop, &QEventLoop::quit);
    timer.start(5000);
    loop.exec();
    ReplyData result{reply->readAll(), reply->attribute(QNetworkRequest::HttpStatusCodeAttribute).toInt(),
        reply->rawHeader("Content-Range"), reply->errorString()};
    reply->deleteLater();
    return result;
}

ReplyData post(QNetworkAccessManager& manager, const QNetworkRequest& request, const QByteArray& body) {
    QEventLoop loop;
    auto* reply = manager.post(request, body);
    QTimer timer;
    timer.setSingleShot(true);
    QObject::connect(&timer, &QTimer::timeout, reply, &QNetworkReply::abort);
    QObject::connect(reply, &QNetworkReply::finished, &loop, &QEventLoop::quit);
    timer.start(5000);
    loop.exec();
    ReplyData result{reply->readAll(), reply->attribute(QNetworkRequest::HttpStatusCodeAttribute).toInt(),
        reply->rawHeader("Content-Range"), reply->errorString()};
    reply->deleteLater();
    return result;
}

}  // namespace

int main(int argc, char** argv) {
    QCoreApplication application(argc, argv);
    QTemporaryDir temporary;
    if (!temporary.isValid()) return EXIT_FAILURE;
    const auto bam_path = temporary.filePath("sample.bam");
    const auto index_path = temporary.filePath("sample.bam.bai");
    QFile bam(bam_path);
    QFile index(index_path);
    if (!bam.open(QIODevice::WriteOnly) || bam.write("0123456789abcdef") != 16) {
        std::cerr << "Could not create IGV server fixtures\n";
        return EXIT_FAILURE;
    }
    bam.close();
    if (!index.open(QIODevice::WriteOnly) || index.write("index-data") != 10) {
        std::cerr << "Could not create IGV server fixtures\n";
        return EXIT_FAILURE;
    }
    index.close();

    bamseek::IgvJsServer server;
    const auto viewer_url = server.viewer_url();
    if (viewer_url.isEmpty()) {
        std::cout << "Skipping loopback IGV.js integration checks: "
                  << server.error_string().toStdString() << '\n';
        return EXIT_SUCCESS;
    }
    if (server.viewer_url() != viewer_url || !viewer_url.path().startsWith("/viewer/")) {
        std::cerr << "Viewer URL must be stable and token-scoped\n";
        return EXIT_FAILURE;
    }

    server.set_viewer_state(
        {bamseek::ViewerBam{bam_path, index_path, "sample.bam", true},
         bamseek::ViewerBam{"https://example.org/remote.bam", {}, "remote.bam", false}},
        QJsonObject{{"genome", "hg19"}});
    int provided_bam = -1;
    qint64 provided_start = -1;
    qint64 provided_end = -1;
    server.set_base_count_provider([&](int bam, const QString& contig, qint64 start, qint64 end,
                                       bamseek::IgvJsServer::JsonReply reply) {
        provided_bam = bam;
        provided_start = start;
        provided_end = end;
        reply(200, "{\"contig\":\"" + contig.toUtf8() + "\"}");
    });
    QString submitted_target;
    QString submitted_mode;
    QString submitted_text;
    server.set_variant_submission_handler([&](const QString& target, const QString& mode, const QString& text) {
        submitted_target = target;
        submitted_mode = mode;
        submitted_text = text;
        return QString("accepted");
    });

    QNetworkAccessManager manager;
    const auto api = [&](const QString& path) { return QNetworkRequest(viewer_url.resolved(QUrl(path))); };

    const auto state = get(manager, api("api/state"));
    const QList<QByteArray> required{"\"genome\":\"hg19\"", "\"name\":\"sample.bam\"", "\"role\":\"current\"",
        "\"role\":\"historical\"", "\"url\":\"https://example.org/remote.bam\"", "/index/0.bai\"",
        "\"version\":1"};
    if (state.status != 200) {
        std::cerr << "Viewer state request failed: " << state.status << ' ' << state.error.toStdString() << '\n';
        return EXIT_FAILURE;
    }
    for (const auto& value : required) {
        if (!state.body.contains(value)) {
            std::cerr << "Viewer state is missing: " << value.constData() << '\n';
            return EXIT_FAILURE;
        }
    }
    if (state.body.contains(bam_path.toUtf8()) || state.body.contains(index_path.toUtf8())) {
        std::cerr << "Viewer state must not expose local paths\n";
        return EXIT_FAILURE;
    }

    auto range_request = api("bam/0");
    range_request.setRawHeader("Range", "bytes=2-5");
    const auto range = get(manager, range_request);
    if (range.status != 206 || range.body != "2345" || range.content_range != "bytes 2-5/16") {
        std::cerr << "Local BAM range response failed: " << range.status << ' ' << range.body.constData()
                  << ' ' << range.content_range.constData() << '\n';
        return EXIT_FAILURE;
    }
    const auto index_reply = get(manager, api("index/0.bai"));
    if (index_reply.status != 200 || index_reply.body != "index-data") {
        std::cerr << "Local index response failed\n";
        return EXIT_FAILURE;
    }
    if (get(manager, api("bam/1")).status != 404) {
        std::cerr << "Remote BAMs must not be proxied\n";
        return EXIT_FAILURE;
    }

    const auto counts = get(manager, api("api/counts?bam=0&chr=chr9&start=5073740&end=5073800"));
    if (counts.status != 200 || counts.body != "{\"contig\":\"chr9\"}" || provided_bam != 0
        || provided_start != 5073740 || provided_end != 5073800) {
        std::cerr << "Base-count request was not delegated: " << counts.status << '\n';
        return EXIT_FAILURE;
    }
    if (get(manager, api("api/counts?bam=7&chr=chr9&start=1&end=2")).status != 400) {
        std::cerr << "Out-of-range BAM ids must be rejected\n";
        return EXIT_FAILURE;
    }

    auto submission = api("api/variants");
    submission.setHeader(QNetworkRequest::ContentTypeHeader, "application/json");
    const auto posted = post(manager, submission, R"({"target":"historical","mode":"append","text":"chr9:5073770 G>T"})");
    if (posted.status != 200 || !posted.body.contains("accepted") || submitted_target != "historical"
        || submitted_mode != "append"
        || submitted_text != "chr9:5073770 G>T") {
        std::cerr << "Variant submission failed: " << posted.status << '\n';
        return EXIT_FAILURE;
    }

    QUrl wrong_token = viewer_url;
    wrong_token.setPath("/viewer/not-the-token/api/state");
    if (get(manager, QNetworkRequest(wrong_token)).status != 404) {
        std::cerr << "Requests without the session token must be rejected\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
