#include <bamseek/main_window.hpp>

#include <QApplication>
#include <QDir>
#include <QFileInfo>
#include <QIcon>
#include <QPainter>
#include <QPixmap>
#include <QSvgRenderer>

namespace {

QIcon applicationIcon() {
    QSvgRenderer renderer(QStringLiteral(":/logo.svg"));
    if (!renderer.isValid()) {
        return {};
    }

    QPixmap pixmap(512, 512);
    pixmap.fill(Qt::transparent);
    QPainter painter(&pixmap);
    renderer.render(&painter);
    return QIcon(pixmap);
}

// HTTPS reads go through HTSlib's libcurl. The Windows (MSYS2) libcurl looks
// for certificates at a path inside the MSYS2 installation, so the installer
// ships ca-bundle.crt next to the executable and HTSlib is pointed at it.
// HTSlib honours CURL_CA_BUNDLE; a value the user already set is kept.
void use_bundled_certificates() {
#ifdef Q_OS_WIN
    if (qEnvironmentVariableIsSet("CURL_CA_BUNDLE")) return;
    const auto bundle = QDir(QCoreApplication::applicationDirPath()).filePath(QStringLiteral("ca-bundle.crt"));
    if (QFileInfo::exists(bundle)) qputenv("CURL_CA_BUNDLE", QDir::toNativeSeparators(bundle).toLocal8Bit());
#endif
}

}  // namespace

int main(int argc, char* argv[]) {
    QApplication application(argc, argv);
    application.setApplicationName("BAM Seek");
    application.setOrganizationName("BAM Seek");
    application.setWindowIcon(applicationIcon());
    use_bundled_certificates();
    bamseek::MainWindow window;
    window.show();
    return application.exec();
}
