#pragma once

#include <bamseek/query.hpp>

#include <QObject>
#include <QHash>
#include <QString>
#include <QUrl>

class QTcpServer;
class QTcpSocket;

namespace bamseek {

// Serves short-lived igv.js sessions and local alignment files over loopback.
// This avoids exposing local BAM paths to file:// browser pages, which cannot
// reliably issue the indexed range requests igv.js requires.
class IgvJsServer final : public QObject {
public:
    explicit IgvJsServer(QObject* parent = nullptr);

    [[nodiscard]] QUrl session_url(
        const QString& bam_path, const QString& index_path, const VariantQuery& query, const QString& sample_name,
        const QString& genome = "hg19");
    [[nodiscard]] QString error_string() const;

private:
    struct Session {
        QString bam_path;
        QString index_path;
        VariantQuery query;
        QString sample_name;
        QString genome;
    };

    void accept_connections();
    void process_request(QTcpSocket* socket, const QByteArray& request);
    void serve_session(QTcpSocket* socket, const QString& token, const Session& session);
    void serve_file(QTcpSocket* socket, const QString& path, const QByteArray& range_header, bool head_only);

    QTcpServer* server_{};
    QHash<QString, Session> sessions_;
};

}  // namespace bamseek
