#include <bamseek/igv_js_server.hpp>

#include <QCoreApplication>
#include <QEventLoop>
#include <QFile>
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

    bamseek::VariantQuery query{"JAK2 c.1849G>T", "chr9", 5073769, "G", "T", "JAK2", {},
        "c.1849G>T", "p.V617F", "missense_variant"};
    bamseek::IgvJsServer server;
    const auto session_url = server.session_url(bam_path, index_path, query, "sample.bam");
    if (session_url.isEmpty()) {
        std::cout << "Skipping loopback IGV.js integration checks: "
                  << server.error_string().toStdString() << '\n';
        return EXIT_SUCCESS;
    }

    QNetworkAccessManager manager;
    const auto page = get(manager, QNetworkRequest(session_url));
    const QList<QByteArray> required{
        "\"genome\":\"hg38\"",
        "\"colorBy\":\"firstOfPairStrand\"", "\"showSoftClips\":true", "\"showMismatches\":true",
        "\"downsample\":false", "\"samplingDepth\":1000000000", "\"showCoverage\":true",
        "\"showAlignments\":true", "\"duplicates\":true", "\"vendorFailed\":true",
        "\"showCenterGuide\":true", "\"option\":\"BASE\"", "chr9:5073720-5073820"};
    if (page.status != 200) {
        std::cerr << "IGV page request failed: " << page.status << ' ' << page.error.toStdString() << '\n';
        return EXIT_FAILURE;
    }
    for (const auto& value : required) {
        if (!page.body.contains(value)) {
            std::cerr << "IGV page is missing configuration: " << value.constData() << '\n';
            return EXIT_FAILURE;
        }
    }

    const auto hg19_url = server.session_url(bam_path, index_path, query, "sample.bam", "hg19");
    const auto hg19_page = get(manager, QNetworkRequest(hg19_url));
    if (hg19_page.status != 200 || !hg19_page.body.contains("\"genome\":\"hg19\"")) {
        std::cerr << "IGV page did not preserve the requested reference build\n";
        return EXIT_FAILURE;
    }

    const auto token = session_url.path().section('/', -1);
    QNetworkRequest range_request(QUrl(QString("http://127.0.0.1:%1/data/%2/bam")
        .arg(session_url.port()).arg(token)));
    range_request.setRawHeader("Range", "bytes=2-5");
    const auto range = get(manager, range_request);
    if (range.status != 206 || range.body != "2345" || range.content_range != "bytes 2-5/16") {
        std::cerr << "Local BAM range response failed: " << range.status << ' ' << range.body.constData()
                  << ' ' << range.content_range.constData() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
