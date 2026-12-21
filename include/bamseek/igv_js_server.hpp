#pragma once

#include <QByteArray>
#include <QJsonObject>
#include <QList>
#include <QObject>
#include <QString>
#include <QUrl>

#include <functional>

class QTcpServer;
class QTcpSocket;

namespace bamseek {

struct ViewerBam {
    QString path;        // Local path or HTTPS URL.
    QString index_path;  // Local index path; empty for HTTPS BAMs (igv.js discovers it).
    QString name;
    bool current = false;
};

// Serves the bundled igv.js visualization page, its JSON state, and local
// alignment byte ranges over loopback. Local BAM paths never appear in the
// page: igv.js reads them through unguessable session URLs because file://
// pages cannot reliably issue the indexed range requests igv.js requires.
class IgvJsServer final : public QObject {
public:
    using JsonReply = std::function<void(int status, const QByteArray& json)>;
    // Called with a BAM id from the current state and a zero-based, half-open
    // window. The provider must call reply exactly once, possibly later.
    using BaseCountProvider = std::function<void(int bam, const QString& contig, qint64 start, qint64 end, JsonReply reply)>;
    // Receives variant text extracted from a pasted image. target is "current"
    // or "historical"; mode is "replace" or "append". Returns a short status
    // message for the page.
    using VariantSubmissionHandler =
        std::function<QString(const QString& target, const QString& mode, const QString& text)>;

    explicit IgvJsServer(QObject* parent = nullptr);

    // Stable for the lifetime of the server. Empty if the server cannot listen.
    [[nodiscard]] QUrl viewer_url();
    [[nodiscard]] QString error_string() const;
    [[nodiscard]] int state_version() const noexcept { return state_version_; }

    // Replaces the state served to the page and bumps its version. The server
    // adds a "bams" array with loopback (or HTTPS) track URLs for each BAM.
    void set_viewer_state(const QList<ViewerBam>& bams, const QJsonObject& state);
    void set_base_count_provider(BaseCountProvider provider) { base_count_provider_ = std::move(provider); }
    void set_variant_submission_handler(VariantSubmissionHandler handler) { variant_handler_ = std::move(handler); }

private:
    bool ensure_listening();
    void accept_connections();
    void process_request(QTcpSocket* socket, const QByteArray& head, const QByteArray& body);
    void serve_viewer(QTcpSocket* socket, const QByteArray& method, const QStringList& parts,
                      const QUrl& url, const QByteArray& head, const QByteArray& body);
    void serve_asset(QTcpSocket* socket, const QString& relative_path, bool head_only);
    void serve_file(QTcpSocket* socket, const QString& path, const QByteArray& range_header, bool head_only);
    [[nodiscard]] QByteArray state_json() const;

    QTcpServer* server_{};
    QString token_;
    QList<ViewerBam> bams_;
    QJsonObject state_;
    int state_version_ = 0;
    BaseCountProvider base_count_provider_;
    VariantSubmissionHandler variant_handler_;
};

}  // namespace bamseek
