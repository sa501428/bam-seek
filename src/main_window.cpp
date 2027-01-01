#include <bamseek/main_window.hpp>
#include <bamseek/variant_cards.hpp>
#include <bamseek/visualization_panel.hpp>

#include <bamseek/disease_panel.hpp>
#include <bamseek/external_resources.hpp>
#include <bamseek/igv_command_receiver.hpp>
#include <bamseek/query.hpp>

#include <QApplication>
#include <QCheckBox>
#include <QClipboard>
#include <QComboBox>
#include <QDateTime>
#include <QDoubleValidator>
#include <QDesktopServices>
#include <QDragEnterEvent>
#include <QFileDialog>
#include <QFileInfo>
#include <QFontDatabase>
#include <QFontMetrics>
#include <QFrame>
#include <QFuture>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QIntValidator>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QMessageBox>
#include <QMimeData>
#include <QPalette>
#include <QPlainTextEdit>
#include <QProgressBar>
#include <QPushButton>
#include <QScrollArea>
#include <QSettings>
#include <QSignalBlocker>
#include <QSize>
#include <QSplitter>
#include <QStyleHints>
#include <QTabWidget>
#include <QTableWidget>
#include <QTableWidgetItem>
#include <QTextCursor>
#include <QTextDocument>
#include <QTabBar>
#include <QTimer>
#include <QUrl>
#include <QVBoxLayout>
#include <QWidget>
#include <QThread>
#include <QThreadPool>
#include <QtConcurrentMap>
#include <QtConcurrentRun>

#include <algorithm>
#include <cctype>
#include <condition_variable>
#include <functional>
#include <map>
#include <mutex>
#include <optional>
#include <unordered_map>
#include <stdexcept>
#include <tuple>
#include <utility>

#ifndef BAM_SEEK_VERSION
#define BAM_SEEK_VERSION "unknown"
#endif

namespace bamseek {
namespace {

QString display_query(const VariantQuery& query) {
    const auto genomic = QString::fromStdString(query.contig) + ':' + QString::number(query.position + 1) + ' '
        + QString::fromStdString(query.reference) + '>' + QString::fromStdString(query.alternate);
    if (query.gene.empty()) return genomic;
    QString clinical = QString::fromStdString(query.gene);
    if (!query.variant_type.empty()) clinical += ' ' + QString::fromStdString(query.variant_type);
    if (!query.coding_change.empty()) {
        clinical += ' ';
        if (!query.transcript.empty()) clinical += QString::fromStdString(query.transcript) + ':';
        clinical += QString::fromStdString(query.coding_change);
    }
    if (!query.protein_change.empty()) clinical += ' ' + QString::fromStdString(query.protein_change);
    return clinical + "  ·  " + genomic;
}

// Long indel alleles are shortened on cards; the full allele is in the tooltip.
QString card_allele(const std::string& allele) {
    const auto text = QString::fromStdString(allele);
    return text.size() <= 12 ? text : text.left(6) + QChar(0x2026) + QString(" (%1 bp)").arg(text.size());
}

// As display_query, with long alleles cut to their first bases and length.
QString short_query(VariantQuery query) {
    query.reference = card_allele(query.reference).toStdString();
    query.alternate = card_allele(query.alternate).toStdString();
    return display_query(query);
}

std::string normalized_gene(std::string gene) {
    std::transform(gene.begin(), gene.end(), gene.begin(), [](const unsigned char character) {
        return static_cast<char>(std::toupper(character));
    });
    return gene;
}

QString display_phase_name(const PhaseClassification classification) {
    switch (classification) {
        case PhaseClassification::cis: return "Cis";
        case PhaseClassification::trans: return "Trans";
        case PhaseClassification::indeterminate: return "Indeterminate";
        case PhaseClassification::too_far_apart: return "Too far apart to phase";
    }
    return "Indeterminate";
}

QString display_dev_local_phase_name(const DevLocalPhaseClassification classification) {
    switch (classification) {
        case DevLocalPhaseClassification::cis: return "Cis-linked";
        case DevLocalPhaseClassification::trans: return "Trans";
        case DevLocalPhaseClassification::unresolved: return "Unresolved";
    }
    return "Unresolved";
}

QString phase_finding_name(const PhaseClassification classification) {
    switch (classification) {
        case PhaseClassification::cis: return "Phased — cis";
        case PhaseClassification::trans: return "Phased — trans";
        case PhaseClassification::indeterminate: return "Not resolved";
        case PhaseClassification::too_far_apart: return "Not directly phaseable";
    }
    return "Not resolved";
}

int phase_finding_rank(const PhaseClassification classification) {
    switch (classification) {
        case PhaseClassification::cis: return 0;
        case PhaseClassification::trans: return 1;
        case PhaseClassification::indeterminate: return 2;
        case PhaseClassification::too_far_apart: return 3;
    }
    return 2;
}

QString phase_interpretation(const PhaseEvidence& phase) {
    QString result;
    switch (phase.classification) {
        case PhaseClassification::cis:
            result = "Resolved in cis.";
            break;
        case PhaseClassification::trans:
            result = "Resolved in trans.";
            break;
        case PhaseClassification::indeterminate:
            result = phase.direct_phasing_possible
                ? "Direct linkage was observed, but the phase was not resolved."
                : "The phase was not resolved.";
            break;
        case PhaseClassification::too_far_apart:
            result = "Not directly phaseable.";
            break;
    }
    if (!phase.reason.empty()) result += " " + QString::fromStdString(phase.reason);
    return result;
}

bool same_genomic_allele(const VariantQuery& left, const VariantQuery& right) {
    return VisualizationPanel::variant_key(left) == VisualizationPanel::variant_key(right);
}

QString sanitized_resource_uri(const QString& path) {
    if (!path.startsWith("https://")) return path;
    QUrl sanitized(path);
    sanitized.setUserName({});
    sanitized.setPassword({});
    sanitized.setQuery({});
    sanitized.setFragment({});
    return sanitized.toString();
}

QString resource_label(const QString& path) {
    const auto name = path.startsWith("https://") ? QFileInfo(QUrl(path).path()).fileName() : QFileInfo(path).fileName();
    return name.isEmpty() ? sanitized_resource_uri(path) : name;
}

// A label for each BAM: its file name, with as many parent folders as it takes
// to tell different BAMs apart (2023/tumor.bam and 2024/tumor.bam).
QHash<QString, QString> resource_labels(const QStringList& paths) {
    QHash<QString, QStringList> parts;
    QHash<QString, int> names;
    for (const auto& path : paths) {
        if (parts.contains(path)) continue;
        const QUrl url(path);
        auto pieces = (path.startsWith("https://") ? url.host() + url.path() : QDir::fromNativeSeparators(path)).split('/');
        for (qsizetype i = pieces.size() - 1; i >= 0; --i) {
            if (pieces[i] == "." || (i > 0 && pieces[i].isEmpty())) pieces.removeAt(i);
        }
        parts.insert(path, pieces);
        ++names[resource_label(path)];
    }
    QHash<QString, QString> labels;
    for (auto item = parts.cbegin(); item != parts.cend(); ++item) {
        auto label = resource_label(item.key());
        if (names.value(label) > 1) {
            const auto& own = item.value();
            const auto shared_with_another = [&](const qsizetype size) {
                return std::any_of(parts.cbegin(), parts.cend(), [&](const QStringList& other) {
                    return other != own && other.last(std::min(size, other.size())) == own.last(size);
                });
            };
            qsizetype size = std::min<qsizetype>(1, own.size());
            while (size < own.size() && shared_with_another(size)) ++size;
            label = own.last(size).join('/');
        }
        labels.insert(item.key(), label);
    }
    return labels;
}

std::string sanitized_error(std::string message, const QString& resource) {
    auto sanitized = QString::fromStdString(message);
    if (resource.startsWith("https://")) sanitized.replace(resource, sanitized_resource_uri(resource));
    return sanitized.toStdString();
}

// One spelling for every path or link to the same file, so that a BAM is not taken for two samples.
QString resource_identity(const QString& path) {
    if (path.startsWith("https://")) return QUrl(path).adjusted(QUrl::RemoveFragment).toString(QUrl::FullyEncoded);
    const auto canonical = QFileInfo(path).canonicalFilePath();
    return canonical.isEmpty() ? path : canonical;  // Empty when the file is gone.
}

bool lists_resource(const QStringList& paths, const QString& path) {
    return paths.contains(path) || std::any_of(paths.begin(), paths.end(), [identity = resource_identity(path)](const auto& other) {
        return resource_identity(other) == identity;
    });
}

QString index_path_for(const QString& bam) {
    const QFileInfo info(bam);
    const QStringList candidates{
        bam + ".bai",
        bam + ".csi",
        info.absolutePath() + '/' + info.completeBaseName() + ".bai",
        info.absolutePath() + '/' + info.completeBaseName() + ".csi",
    };
    for (const auto& candidate : candidates) {
        if (QFileInfo::exists(candidate)) return candidate;
    }
    return {};
}

QStringList nonempty_lines(const QPlainTextEdit* edit) {
    QStringList result;
    for (auto line : edit->toPlainText().split('\n')) {
        line = line.trimmed();
        if (!line.isEmpty()) result.append(line);
    }
    return result;
}

void append_resource_lines(QPlainTextEdit* edit, const QStringList& paths) {
    auto existing = edit->toPlainText();
    if (!existing.isEmpty() && !existing.endsWith('\n')) existing += '\n';
    edit->setPlainText(existing + paths.join('\n'));
    auto cursor = edit->textCursor();
    cursor.movePosition(QTextCursor::End);
    edit->setTextCursor(cursor);
}

// Said beside results that a changed setting or variant list no longer matches.
QLabel* outdated_label(QWidget* parent) {
    auto* label = new QLabel(parent);
    label->setObjectName("CautionLabel");
    label->setWordWrap(true);
    label->setVisible(false);
    return label;
}

QString percent(const double fraction) {
    return QString::number(fraction * 100.0, 'f', 3) + '%';
}

QString variant_origin_label(const VariantOrigin origin) {
    if (origin == VariantOrigin::current) return "Current only";
    if (origin == VariantOrigin::historical) return "Historical only";
    return "Both";
}

bool evidence_present(const VariantEvidence& evidence) {
    return evidence.counts.alternate_reads > 0 || evidence.counts.alternate_reads_outside_vaf > 0
        || (evidence.molecule_counts_available && evidence.counts.alternate_molecules > 0);
}

QString outside_vaf_label(const EvidenceCounts& counts) {
    return QString("%1 more ALT read(s) not comparable with REF, so not in VAF").arg(counts.alternate_reads_outside_vaf);
}

QString compact_label(const QString& label, const QFont& font) {
    return QFontMetrics(font).elidedText(label, Qt::ElideMiddle, 176);
}

QLabel* section_title(const QString& text, QWidget* parent) {
    auto* label = new QLabel(text, parent);
    label->setObjectName("SectionTitle");
    return label;
}

QLabel* muted_label(const QString& text, QWidget* parent) {
    auto* label = new QLabel(text, parent);
    label->setObjectName("MutedLabel");
    label->setWordWrap(true);
    return label;
}

QLabel* role_label(const QString& text, const char* object_name, QWidget* parent) {
    auto* label = new QLabel(text, parent);
    label->setObjectName(object_name);
    return label;
}

struct ClassifiedInput {
    std::vector<ClassifiedVariant> variants;
    std::size_t issues{};
};

// Structured variants from the Current and Historical boxes, deduplicated and
// labelled by origin exactly as a calculation would classify them.
ClassifiedInput classified_input(const QPlainTextEdit* current_edit, const QPlainTextEdit* historical_edit) {
    auto current = parse_queries(current_edit->toPlainText().toStdString());
    auto historical = parse_queries(historical_edit->toPlainText().toStdString());
    std::vector<VariantQuery> current_variants;
    std::vector<VariantQuery> historical_variants;
    ClassifiedInput result;
    result.issues = current.errors.size() + historical.errors.size();
    const auto collect = [&result](ParsedQueries& parsed, std::vector<VariantQuery>& variants) {
        for (auto& query : parsed.queries) {
            if (auto* variant = std::get_if<VariantQuery>(&query)) variants.push_back(std::move(*variant));
            else ++result.issues;
        }
    };
    collect(current, current_variants);
    collect(historical, historical_variants);
    result.variants = classify_variants(current_variants, historical_variants);
    return result;
}

// Table item data: the keys of the two variants that a phasing row is about.
constexpr int pair_keys_role = Qt::UserRole + 1;

QStringList pair_keys(const VariantQuery& first, const VariantQuery& second) {
    return {VisualizationPanel::variant_key(first), VisualizationPanel::variant_key(second)};
}

// The classified input without the variants marked NOCALL.
ClassifiedInput without_no_calls(ClassifiedInput input, const QSet<QString>& no_call_keys) {
    std::erase_if(input.variants, [&](const ClassifiedVariant& item) {
        return no_call_keys.contains(VisualizationPanel::variant_key(item.query));
    });
    return input;
}

QString premium_style(const bool dark) {
    QString style = R"QSS(
QMainWindow, QWidget#AppRoot {
    background: @BG@;
    color: @TEXT@;
}
QWidget {
    font-size: 13px;
    color: @TEXT@;
}
QTabWidget#WorkspaceTabs::pane {
    border: 0;
    background: @BG@;
}
QTabWidget#WorkspaceTabs QTabBar::tab {
    background: transparent;
    color: @MUTED@;
    border: 0;
    border-bottom: 2px solid transparent;
    padding: 13px 24px;
    margin-right: 4px;
    font-weight: 600;
}
QTabWidget#WorkspaceTabs QTabBar::tab:selected {
    color: @TAB_SELECTED@;
    border-bottom: 2px solid #7c6cff;
}
QTabWidget#WorkspaceTabs QTabBar::tab:hover { color: @TAB_HOVER@; }
QFrame#Card {
    background: @CARD@;
    border: 1px solid @BORDER@;
    border-radius: 14px;
}
QFrame#SampleCard {
    background: @SAMPLE_CARD@;
    border: 1px solid @BORDER@;
    border-radius: 11px;
}
QFrame#SummaryPanel {
    background: @SUMMARY@;
    border: 1px solid @SUMMARY_BORDER@;
    border-radius: 10px;
}
QScrollArea { border: 0; background: @BG@; }
QScrollArea > QWidget > QWidget { background: @BG@; }
QLabel#SectionTitle { font-size: 16px; font-weight: 650; color: @TAB_SELECTED@; }
QLabel#SampleName { font-size: 14px; font-weight: 650; color: @TAB_SELECTED@; }
QLabel#MutedLabel { color: @MUTED@; }
QLabel#CautionLabel { color: @CAT_HISTORY_TEXT@; font-weight: 600; }
QLabel#Pill {
    color: @PILL_TEXT@;
    background: @PILL_BG@;
    border: 1px solid @PILL_BORDER@;
    border-radius: 10px;
    padding: 3px 10px;
    font-weight: 600;
}
QLabel#CurrentRole, QLabel#HistoricalRole {
    border-radius: 8px;
    padding: 3px 9px;
    font-weight: 650;
}
QLabel#CurrentRole { color: @CURRENT_TEXT@; background: @CURRENT_BG@; border: 1px solid @CURRENT_BORDER@; }
QLabel#HistoricalRole { color: @HISTORY_TEXT@; background: @HISTORY_BG@; border: 1px solid @HISTORY_BORDER@; }
QLabel#CategoryCurrent, QLabel#CategoryHistorical, QLabel#CategoryBoth {
    border-radius: 8px;
    padding: 3px 9px;
    font-weight: 650;
}
QLabel#CategoryCurrent { color: @CAT_CURRENT_TEXT@; background: @CAT_CURRENT_BG@; border: 1px solid @CAT_CURRENT_BORDER@; }
QLabel#CategoryHistorical { color: @CAT_HISTORY_TEXT@; background: @CAT_HISTORY_BG@; border: 1px solid @CAT_HISTORY_BORDER@; }
QLabel#CategoryBoth { color: @CAT_BOTH_TEXT@; background: @CAT_BOTH_BG@; border: 1px solid @CAT_BOTH_BORDER@; }
QPlainTextEdit, QLineEdit, QComboBox, QListWidget, QTableWidget, QTreeWidget {
    background: @FIELD@;
    color: @TEXT@;
    border: 1px solid @FIELD_BORDER@;
    border-radius: 9px;
    selection-background-color: @SELECT@;
    selection-color: @SELECT_TEXT@;
}
QPlainTextEdit, QLineEdit, QComboBox, QListWidget { padding: 8px; }
QPlainTextEdit, QLineEdit { placeholder-text-color: @MUTED@; }
QLineEdit:disabled, QComboBox:disabled { color: @DISABLED_TEXT@; background: @DISABLED_BG@; border-color: @DISABLED_BORDER@; }
QComboBox { padding-right: 26px; }
QComboBox::drop-down { border: 0; width: 26px; }
QComboBox::down-arrow, QToolButton::menu-indicator { image: url(@ARROW@); width: 11px; height: 11px; }
QComboBox QAbstractItemView {
    background: @FIELD@;
    color: @TEXT@;
    border: 1px solid @FIELD_BORDER@;
    selection-background-color: @LIST_SELECTED@;
    selection-color: @SELECT_TEXT@;
    outline: 0;
}
QPlainTextEdit:focus, QLineEdit:focus, QComboBox:focus, QListWidget:focus, QTableWidget:focus, QTreeWidget:focus {
    border: 1px solid #796cff;
}
QPlainTextEdit#SummaryBox {
    background: @SUMMARY@;
    border: 1px solid @SUMMARY_BORDER@;
    padding: 12px;
}
QListWidget::item { border-radius: 7px; padding: 6px; margin: 2px 0; }
QListWidget::item:selected, QTreeWidget::item:selected { background: @LIST_SELECTED@; color: @SELECT_TEXT@; }
QPushButton, QToolButton {
    background: @BUTTON@;
    color: @BUTTON_TEXT@;
    border: 1px solid @BUTTON_BORDER@;
    border-radius: 9px;
    padding: 8px 14px;
    font-weight: 600;
}
QPushButton:hover, QToolButton:hover { background: @BUTTON_HOVER@; border-color: @BUTTON_HOVER_BORDER@; }
QPushButton:pressed, QToolButton:pressed { background: @BUTTON_PRESSED@; }
QPushButton:checked { color: @IGV_TEXT@; background: @IGV_BG@; border-color: @IGV_BORDER@; }
QPushButton#CompactButton { padding: 8px 0; }
QPushButton#ToolbarButton { padding: 8px 9px; }
QToolButton { padding-left: 9px; padding-right: 24px; }
QToolButton::menu-indicator { subcontrol-origin: padding; subcontrol-position: center right; right: 8px; }
QPushButton:disabled { color: @DISABLED_TEXT@; background: @DISABLED_BG@; border-color: @DISABLED_BORDER@; }
QPushButton#PrimaryButton {
    color: #ffffff;
    background: #6f5cf6;
    border: 1px solid #8575ff;
    padding: 10px 20px;
}
QPushButton#PrimaryButton:hover { background: #5f4be6; }
QPushButton#PrimaryButton:disabled {
    color: @DISABLED_TEXT@;
    background: @DISABLED_BG@;
    border-color: @DISABLED_BORDER@;
}
QPushButton#DangerButton { color: @DANGER@; }
QPushButton#DangerButton:disabled {
    color: @DISABLED_TEXT@;
    background: @DISABLED_BG@;
    border-color: @DISABLED_BORDER@;
}
QPushButton#ThemeButton { padding: 5px 11px; margin: 5px 2px 5px 8px; }
QPushButton#IgvButton { padding: 5px 10px; color: @IGV_TEXT@; background: @IGV_BG@; border-color: @IGV_BORDER@; }
QPushButton#IgvButton:hover { background: @IGV_HOVER@; border-color: @IGV_HOVER_BORDER@; }
QPushButton#ViewToggle { padding: 4px 11px; }
QPushButton#NoCallButton { padding: 5px 10px; font-weight: 600; }
QTableWidget QPushButton, QTableWidget QPushButton#IgvButton, QTableWidget QPushButton#NoCallButton { padding: 2px 7px; }
QTableWidget#EvidenceTable QHeaderView::section { padding: 9px 4px; }
QTableWidget#EvidenceTable::item { padding: 6px 2px; }
QPushButton#NoCallButton:checked { color: @NOCALL_TEXT@; background: @NOCALL_BG@; border-color: @NOCALL_BORDER@; }
QProgressBar {
    border: 1px solid @FIELD_BORDER@;
    border-radius: 6px;
    background: @FIELD@;
    color: @TEXT@;
    text-align: center;
    max-height: 14px;
    font-size: 11px;
}
QProgressBar::chunk { background: @PROGRESS@; border-radius: 5px; }
QHeaderView { background: @HEADER@; }
QHeaderView::section {
    background: @HEADER@;
    color: @HEADER_TEXT@;
    border: 0;
    border-bottom: 1px solid @HEADER_BORDER@;
    padding: 9px 8px;
    font-weight: 600;
}
QTableWidget {
    gridline-color: @HEADER_BORDER@;
    alternate-background-color: @ALT_ROW@;
}
QTableWidget::item { padding: 6px; }
QTableWidget::item:selected { background: @TABLE_SELECT@; color: @SELECT_TEXT@; }
QScrollBar:vertical { background: transparent; width: 10px; margin: 2px; }
QScrollBar::handle:vertical { background: @SCROLL@; border-radius: 3px; min-height: 28px; }
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height: 0; }
QScrollBar:horizontal { background: transparent; height: 10px; margin: 2px; }
QScrollBar::handle:horizontal { background: @SCROLL@; border-radius: 3px; min-width: 28px; }
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal { width: 0; }
QScrollBar::add-page, QScrollBar::sub-page { background: transparent; }
QSplitter::handle { background: transparent; width: 10px; height: 10px; }
QCheckBox { spacing: 8px; color: @CHECK_TEXT@; }
QCheckBox:disabled { color: @DISABLED_TEXT@; }
QCheckBox::indicator, QListWidget::indicator {
    width: 14px;
    height: 14px;
    background: @FIELD@;
    border: 1px solid @CHECK_BORDER@;
    border-radius: 4px;
}
QCheckBox::indicator:hover, QListWidget::indicator:hover { border-color: #7c6cff; }
QCheckBox::indicator:checked, QListWidget::indicator:checked {
    background: #6f5cf6;
    border-color: #6f5cf6;
    image: url(:/resources/check.png);
}
QCheckBox::indicator:disabled, QListWidget::indicator:disabled { border-color: @DISABLED_TEXT@; }
QCheckBox::indicator:checked:disabled, QListWidget::indicator:checked:disabled { background: @DISABLED_TEXT@; }
QMessageBox, QDialog { background: @CARD@; }
QMenu { background: @CARD@; color: @TEXT@; border: 1px solid @FIELD_BORDER@; padding: 4px; }
QMenu::item { padding: 6px 22px; border-radius: 5px; }
QMenu::item:selected { background: @LIST_SELECTED@; color: @SELECT_TEXT@; }
QMenu::item:disabled { color: @DISABLED_TEXT@; }
QToolTip { color: @TOOLTIP_TEXT@; background: @TOOLTIP_BG@; border: 1px solid @TOOLTIP_BORDER@; padding: 5px; }
)QSS";
    const auto replace = [&style](const char* token, const char* dark_color, const char* light_color, const bool use_dark) {
        style.replace(token, use_dark ? dark_color : light_color);
    };
    replace("@BG@", "#0a0e16", "#f4f6fa", dark);
    replace("@TEXT@", "#e8edf6", "#172033", dark);
    replace("@MUTED@", "#98a4b9", "#5b667a", dark);
    replace("@TAB_SELECTED@", "#f4f7fb", "#172033", dark);
    replace("@TAB_HOVER@", "#cfd7e6", "#344054", dark);
    replace("@CARD@", "#111824", "#ffffff", dark);
    replace("@SAMPLE_CARD@", "#0d141f", "#fbfcfe", dark);
    replace("@BORDER@", "#222d3d", "#d9e0ea", dark);
    replace("@PILL_TEXT@", "#b9afff", "#5b48d6", dark);
    replace("@PILL_BG@", "#211d43", "#eeebff", dark);
    replace("@PILL_BORDER@", "#39316d", "#d5ceff", dark);
    replace("@CURRENT_TEXT@", "#c8c1ff", "#5541c8", dark);
    replace("@CURRENT_BG@", "#28234f", "#efedff", dark);
    replace("@CURRENT_BORDER@", "#4a4084", "#d5ceff", dark);
    replace("@HISTORY_TEXT@", "#8fddd2", "#087568", dark);
    replace("@HISTORY_BG@", "#102f31", "#e5f7f4", dark);
    replace("@HISTORY_BORDER@", "#245254", "#b9e4de", dark);
    replace("@CAT_CURRENT_TEXT@", "#c9c2ff", "#563fd1", dark);
    replace("@CAT_CURRENT_BG@", "#28224e", "#efedff", dark);
    replace("@CAT_CURRENT_BORDER@", "#4a4084", "#d3ccff", dark);
    replace("@CAT_HISTORY_TEXT@", "#ffd18a", "#9a5b05", dark);
    replace("@CAT_HISTORY_BG@", "#392710", "#fff4db", dark);
    replace("@CAT_HISTORY_BORDER@", "#6a4820", "#f1d59b", dark);
    replace("@CAT_BOTH_TEXT@", "#88e1d4", "#087568", dark);
    replace("@CAT_BOTH_BG@", "#102f31", "#e5f7f4", dark);
    replace("@CAT_BOTH_BORDER@", "#245254", "#b9e4de", dark);
    replace("@FIELD@", "#0c121c", "#f8fafc", dark);
    replace("@FIELD_BORDER@", "#3a4860", "#b4bfcd", dark);
    replace("@SELECT@", "#5146a8", "#dcd8ff", dark);
    replace("@SELECT_TEXT@", "#ffffff", "#172033", dark);
    replace("@SUMMARY@", "#0e1521", "#fbfcfe", dark);
    replace("@SUMMARY_BORDER@", "#313d52", "#d6dee9", dark);
    replace("@LIST_SELECTED@", "#242d47", "#e9e6ff", dark);
    replace("@BUTTON@", "#1a2331", "#ffffff", dark);
    replace("@BUTTON_TEXT@", "#dce3ef", "#344054", dark);
    replace("@BUTTON_BORDER@", "#45546c", "#b7c1cf", dark);
    replace("@BUTTON_HOVER@", "#222d3d", "#f5f7fb", dark);
    replace("@BUTTON_HOVER_BORDER@", "#62728c", "#8f9caf", dark);
    replace("@BUTTON_PRESSED@", "#151d29", "#e9edf3", dark);
    replace("@IGV_TEXT@", "#c9c2ff", "#563fd1", dark);
    replace("@IGV_BG@", "#28224e", "#efedff", dark);
    replace("@IGV_BORDER@", "#4a4084", "#d3ccff", dark);
    replace("@IGV_HOVER@", "#342d63", "#e5e1ff", dark);
    replace("@IGV_HOVER_BORDER@", "#6559a8", "#b9aeff", dark);
    replace("@DISABLED_TEXT@", "#6f7c93", "#727d90", dark);
    replace("@DISABLED_BG@", "#111722", "#f1f3f6", dark);
    replace("@DISABLED_BORDER@", "#202938", "#e1e5eb", dark);
    replace("@DANGER@", "#f1a5ad", "#c24155", dark);
    replace("@NOCALL_TEXT@", "#ffe1e4", "#ffffff", dark);
    replace("@NOCALL_BG@", "#8a2c3c", "#c24155", dark);
    replace("@NOCALL_BORDER@", "#c2566a", "#a5354a", dark);
    replace("@HEADER@", "#151e2b", "#f2f5f9", dark);
    replace("@HEADER_TEXT@", "#a3b0c5", "#5b667a", dark);
    replace("@HEADER_BORDER@", "#2a3547", "#dce2eb", dark);
    replace("@ALT_ROW@", "#0f1621", "#fafbfc", dark);
    replace("@TABLE_SELECT@", "#262e52", "#e9e6ff", dark);
    replace("@PROGRESS@", "#4a4084", "#cfc8ff", dark);
    replace("@CHECK_BORDER@", "#7b8aa5", "#717c90", dark);
    replace("@ARROW@", ":/resources/arrow_dark.png", ":/resources/arrow_light.png", dark);
    replace("@SCROLL@", "#56647f", "#98a3b4", dark);
    replace("@CHECK_TEXT@", "#cbd3e1", "#344054", dark);
    replace("@TOOLTIP_TEXT@", "#edf2fa", "#ffffff", dark);
    replace("@TOOLTIP_BG@", "#17202d", "#172033", dark);
    replace("@TOOLTIP_BORDER@", "#354156", "#344054", dark);
    return style;
}

// The same colors for what the stylesheet does not reach, such as dialogs, menus and the
// parts that Qt draws itself. Without it they take the colors of the system's own theme.
QPalette theme_palette(const bool dark) {
    const auto color = [dark](const char* dark_color, const char* light_color) { return QColor(dark ? dark_color : light_color); };
    const auto text = color("#e8edf6", "#172033");
    const auto muted = color("#98a4b9", "#5b667a");
    const auto disabled = color("#6f7c93", "#727d90");
    QPalette palette(text, color("#1a2331", "#ffffff"), color("#45546c", "#ffffff"), color("#05080d", "#98a3b4"),
                     color("#303c4f", "#b7c1cf"), text, QColor(Qt::white), color("#0c121c", "#f8fafc"), color("#111824", "#ffffff"));
    palette.setColor(QPalette::AlternateBase, color("#0f1621", "#fafbfc"));
    palette.setColor(QPalette::Highlight, color("#5146a8", "#dcd8ff"));
    palette.setColor(QPalette::HighlightedText, color("#ffffff", "#172033"));
    palette.setColor(QPalette::PlaceholderText, muted);
    palette.setColor(QPalette::Link, color("#b9afff", "#5b48d6"));
    palette.setColor(QPalette::LinkVisited, color("#b9afff", "#5b48d6"));
    palette.setColor(QPalette::ToolTipBase, color("#17202d", "#172033"));
    palette.setColor(QPalette::ToolTipText, color("#edf2fa", "#ffffff"));
    for (const auto role : {QPalette::WindowText, QPalette::Text, QPalette::ButtonText}) {
        palette.setColor(QPalette::Disabled, role, disabled);
    }
    return palette;
}

}  // namespace

MainWindow::MainWindow() {
    viewer_update_timer_ = new QTimer(this);
    viewer_update_timer_->setSingleShot(true);
    viewer_update_timer_->setInterval(200);
    connect(viewer_update_timer_, &QTimer::timeout, this, [this] { update_viewer_state(); });
    setWindowTitle("BAM Seek");
    setAcceptDrops(true);
    resize(1440, 980);
    setMinimumSize(1080, 760);
    setFont(QFontDatabase::systemFont(QFontDatabase::GeneralFont));
    QSettings stored_settings;
    dark_mode_ = stored_settings.value("appearance/dark_mode", true).toBool();
    setStyleSheet(premium_style(dark_mode_));

    auto* root = new QWidget(this);
    root->setObjectName("AppRoot");
    auto* root_layout = new QVBoxLayout(root);
    root_layout->setContentsMargins(20, 14, 20, 18);
    root_layout->setSpacing(0);

    tabs_ = new QTabWidget(root);
    tabs_->setObjectName("WorkspaceTabs");
    tabs_->setDocumentMode(true);
    tabs_->tabBar()->setDrawBase(false);
    theme_button_ = new QPushButton(tabs_);
    theme_button_->setObjectName("ThemeButton");
    tabs_->setCornerWidget(theme_button_, Qt::TopRightCorner);
    apply_theme();

    auto* analysis_page = new QScrollArea(tabs_);
    analysis_page->setWidgetResizable(true);
    analysis_page->setFrameShape(QFrame::NoFrame);
    analysis_page->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    analysis_page->setVerticalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    auto* analysis_content = new QWidget(analysis_page);
    analysis_content->setObjectName("AppRoot");
    analysis_content->setMinimumSize(1020, 680);
    analysis_page->setWidget(analysis_content);
    auto* analysis_layout = new QVBoxLayout(analysis_content);
    analysis_layout->setContentsMargins(4, 14, 8, 8);
    analysis_layout->setSpacing(14);

    auto* input_splitter = new QSplitter(Qt::Horizontal, analysis_content);
    input_splitter->setChildrenCollapsible(false);
    input_splitter->setFixedHeight(340);

    auto* bam_card = new QFrame(input_splitter);
    bam_card->setObjectName("Card");
    auto* bam_layout = new QVBoxLayout(bam_card);
    bam_layout->setContentsMargins(14, 12, 14, 14);
    bam_layout->setSpacing(8);
    auto* bam_header = new QHBoxLayout();
    bam_header->addWidget(section_title("BAM sources", bam_card));
    bam_header->addStretch(1);
    bam_count_ = new QLabel("0 ready", bam_card);
    bam_count_->setObjectName("Pill");
    bam_header->addWidget(bam_count_);
    bam_layout->addLayout(bam_header);
    bam_path_ = new QPlainTextEdit(bam_card);
    bam_path_->setPlaceholderText("/data/sample.bam\nhttps://example.org/sample.bam");
    bam_path_->setMaximumHeight(58);
    bam_layout->addWidget(bam_path_);
    auto* bam_add_row = new QHBoxLayout();
    auto* browse_bam = new QPushButton("Choose files…", bam_card);
    load_bams_button_ = new QPushButton("Add BAMs", bam_card);
    load_bams_button_->setObjectName("PrimaryButton");
    bam_add_row->addWidget(browse_bam);
    bam_add_row->addStretch(1);
    bam_add_row->addWidget(load_bams_button_);
    bam_layout->addLayout(bam_add_row);
    auto* bam_manage_row = new QHBoxLayout();
    bam_manage_row->addWidget(muted_label("Prepared BAMs", bam_card));
    bam_manage_row->addStretch(1);
    remove_bams_button_ = new QPushButton("Remove", bam_card);
    remove_bams_button_->setEnabled(false);
    clear_bams_button_ = new QPushButton("Clear", bam_card);
    clear_bams_button_->setObjectName("DangerButton");
    clear_bams_button_->setEnabled(false);
    bam_manage_row->addWidget(remove_bams_button_);
    bam_manage_row->addWidget(clear_bams_button_);
    bam_layout->addLayout(bam_manage_row);
    loaded_bams_ = new QListWidget(bam_card);
    loaded_bams_->setAlternatingRowColors(false);
    loaded_bams_->setSelectionMode(QAbstractItemView::ExtendedSelection);
    loaded_bams_->setMinimumHeight(70);
    loaded_bams_->setToolTip("Check one BAM to designate the current sample. Unchecked BAMs are historical.");
    bam_layout->addWidget(loaded_bams_, 1);

    auto* variant_card = new QFrame(input_splitter);
    variant_card->setObjectName("Card");
    auto* variant_layout = new QVBoxLayout(variant_card);
    variant_layout->setContentsMargins(14, 12, 14, 14);
    variant_layout->setSpacing(8);
    variant_layout->addWidget(section_title("Variants", variant_card));
    auto* current_header = new QHBoxLayout();
    current_header->addWidget(role_label("Current variants", "CurrentRole", variant_card));
    current_header->addStretch(1);
    clear_current_button_ = new QPushButton("Clear", variant_card);
    clear_current_button_->setToolTip("Remove every current variant (Undo restores them)");
    current_header->addWidget(clear_current_button_);
    variant_layout->addLayout(current_header);
    current_query_text_ = new QPlainTextEdit(variant_card);
    current_query_text_->setPlaceholderText(
        "IGV 9 139390861 NOTCH1 stop_gained c.7330C>T p.Q2444* G A 3.1");
    variant_layout->addWidget(current_query_text_, 1);
    auto* historical_header = new QHBoxLayout();
    historical_header->addWidget(role_label("Historical variants", "HistoricalRole", variant_card));
    historical_header->addStretch(1);
    clear_historical_button_ = new QPushButton("Clear", variant_card);
    clear_historical_button_->setToolTip("Remove every historical variant (Undo restores them)");
    historical_header->addWidget(clear_historical_button_);
    variant_layout->addLayout(historical_header);
    historical_query_text_ = new QPlainTextEdit(variant_card);
    historical_query_text_->setPlaceholderText(
        "5 176943930 DDX41 ENST00000507955.1 MISSENSE c.17C>T p.P6L G A");
    variant_layout->addWidget(historical_query_text_, 1);

    input_splitter->addWidget(bam_card);
    input_splitter->addWidget(variant_card);
    input_splitter->setSizes({580, 700});
    analysis_layout->addWidget(input_splitter, 1);

    auto* action_row = new QHBoxLayout();
    status_ = new QLabel("Add BAMs and variants to begin.", analysis_content);
    status_->setObjectName("MutedLabel");
    run_button_ = new QPushButton("Calculate VAFs", analysis_content);
    run_button_->setObjectName("PrimaryButton");
    run_button_->setEnabled(false);
    progress_ = new QProgressBar(analysis_content);
    progress_->setFixedWidth(220);
    progress_->setTextVisible(true);
    progress_->setVisible(false);
    stop_button_ = new QPushButton("Stop", analysis_content);
    stop_button_->setToolTip("Stop calculating. Results already found are kept; unfinished lookups are dropped.");
    stop_button_->setVisible(false);
    live_timer_ = new QTimer(this);
    live_timer_->setInterval(150);
    connect(live_timer_, &QTimer::timeout, this, [this] { drain_live_results(); });
    status_->setWordWrap(true);
    action_row->addWidget(status_, 1);
    action_row->addWidget(progress_);
    action_row->addWidget(stop_button_);
    action_row->addWidget(run_button_);
    analysis_layout->addLayout(action_row);

    auto* results_card = new QFrame(analysis_content);
    results_card->setObjectName("Card");
    auto* results_layout = new QVBoxLayout(results_card);
    results_layout->setContentsMargins(14, 12, 14, 14);
    results_layout->setSpacing(8);
    auto* results_header = new QHBoxLayout();
    results_header->addWidget(section_title("Variant lookback", results_card));
    results_header->addSpacing(10);
    results_by_variant_button_ = new QPushButton("By variant", results_card);
    results_by_variant_button_->setObjectName("ViewToggle");
    results_by_variant_button_->setToolTip("One card per variant with read and molecule VAF bars for every BAM");
    results_by_sample_button_ = new QPushButton("By sample", results_card);
    results_by_sample_button_->setObjectName("ViewToggle");
    results_by_sample_button_->setToolTip("One table per BAM with every count");
    for (auto* button : {results_by_variant_button_, results_by_sample_button_}) {
        button->setCheckable(true);
        button->setAutoExclusive(true);
        results_header->addWidget(button);
    }
    results_by_variant_ = QSettings().value("results/by_variant", true).toBool();
    (results_by_variant_ ? results_by_variant_button_ : results_by_sample_button_)->setChecked(true);
    const auto set_results_view = [this](const bool by_variant) {
        results_by_variant_ = by_variant;
        QSettings().setValue("results/by_variant", by_variant);
        if (variant_results_view_ != nullptr) variant_results_view_->setVisible(by_variant);
        if (sample_results_view_ != nullptr) sample_results_view_->setVisible(!by_variant);
    };
    connect(results_by_variant_button_, &QPushButton::toggled, this, [set_results_view](const bool checked) {
        if (checked) set_results_view(true);
    });
    connect(results_by_sample_button_, &QPushButton::toggled, this, [set_results_view](const bool checked) {
        if (checked) set_results_view(false);
    });
    results_header->addStretch(1);
    results_header->addWidget(role_label("Current only", "CategoryCurrent", results_card));
    results_header->addWidget(role_label("Historical only", "CategoryHistorical", results_card));
    results_header->addWidget(role_label("Both", "CategoryBoth", results_card));
    results_layout->addLayout(results_header);
    results_layout->addWidget(muted_label(
        "By variant: each variant with its read and molecule VAF in every BAM, current first; bars give 0–10% the first 40% of their width. "
        "By sample: one table per BAM. Category badges describe how each variant relates to the current and historical call sets.",
        results_card));
    results_outdated_label_ = outdated_label(results_card);
    results_layout->addWidget(results_outdated_label_);
    sample_results_container_ = new QWidget(results_card);
    sample_results_layout_ = new QVBoxLayout(sample_results_container_);
    sample_results_layout_->setContentsMargins(0, 4, 0, 4);
    sample_results_layout_->setSpacing(10);
    sample_results_layout_->addWidget(muted_label("Run the analysis to review results.", sample_results_container_));
    results_layout->addWidget(sample_results_container_);

    auto* summary_panel = new QFrame(results_card);
    summary_panel->setObjectName("SummaryPanel");
    auto* summary_layout = new QVBoxLayout(summary_panel);
    summary_layout->setContentsMargins(10, 6, 10, 8);
    summary_layout->setSpacing(5);
    auto* summary_header = new QHBoxLayout();
    summary_header->addWidget(muted_label("Comparison narrative", summary_panel));
    summary_header->addStretch(1);
    copy_summary_button_ = new QPushButton("Copy summary", summary_panel);
    copy_summary_button_->setEnabled(false);
    summary_header->addWidget(copy_summary_button_);
    summary_layout->addLayout(summary_header);
    summary_text_ = new QPlainTextEdit(summary_panel);
    summary_text_->setObjectName("SummaryBox");
    summary_text_->setReadOnly(true);
    summary_text_->setMinimumHeight(120);
    summary_text_->setMaximumHeight(190);
    summary_text_->setPlaceholderText("Run the analysis to generate copy-ready comparison paragraphs.");
    summary_layout->addWidget(summary_text_);
    results_layout->addWidget(summary_panel);
    analysis_layout->addWidget(results_card, 1);

    // Phasing tab: pick variants, then phase every pair of them in every BAM.
    auto* phasing_page = new QScrollArea(tabs_);
    phasing_page->setWidgetResizable(true);
    phasing_page->setFrameShape(QFrame::NoFrame);
    phasing_page->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    auto* phasing_content = new QWidget(phasing_page);
    phasing_content->setObjectName("AppRoot");
    phasing_page->setWidget(phasing_content);
    auto* phasing_page_layout = new QVBoxLayout(phasing_content);
    phasing_page_layout->setContentsMargins(4, 14, 8, 8);
    phasing_page_layout->setSpacing(14);
    auto* phasing_intro = new QFrame(phasing_content);
    phasing_intro->setObjectName("Card");
    auto* phasing_intro_layout = new QVBoxLayout(phasing_intro);
    phasing_intro_layout->setContentsMargins(18, 16, 18, 16);
    phasing_intro_layout->setSpacing(9);
    phasing_intro_layout->addWidget(section_title("Phasing", phasing_intro));
    phasing_intro_layout->addWidget(muted_label(
        "Check the variants to phase, then click Try phasing. Every pair of checked variants is phased in every prepared BAM "
        "from molecules that cover both positions. Variants come from the Current and Historical boxes in the VAF workspace; "
        "support and conflict thresholds are in Settings.",
        phasing_intro));
    auto* phasing_selection_row = new QHBoxLayout();
    phasing_selection_row->setSpacing(8);
    phasing_selection_label_ = muted_label({}, phasing_intro);
    phasing_selection_row->addWidget(phasing_selection_label_, 1);
    phasing_select_same_gene_ = new QPushButton("Check same-gene variants", phasing_intro);
    phasing_select_same_gene_->setToolTip("Check every variant whose gene has at least one other entered variant");
    phasing_selection_row->addWidget(phasing_select_same_gene_);
    phasing_clear_selection_ = new QPushButton("Clear", phasing_intro);
    phasing_clear_selection_->setToolTip("Uncheck every variant");
    phasing_selection_row->addWidget(phasing_clear_selection_);
    phasing_intro_layout->addLayout(phasing_selection_row);
    phasing_variant_container_ = new QWidget(phasing_intro);
    phasing_variant_layout_ = new QVBoxLayout(phasing_variant_container_);
    phasing_variant_layout_->setContentsMargins(0, 0, 0, 0);
    phasing_variant_layout_->setSpacing(6);
    phasing_intro_layout->addWidget(phasing_variant_container_);
    phasing_include_local_ = new QCheckBox("Also try experimental local phasing (slower)", phasing_intro);
    phasing_include_local_->setToolTip(
        "Infers phase from nearby rare and common markers when no single molecule covers both variants. Experimental.");
    phasing_intro_layout->addWidget(phasing_include_local_);
    auto* phasing_actions = new QHBoxLayout();
    phasing_actions->setSpacing(12);
    phasing_run_button_ = new QPushButton("Try phasing", phasing_intro);
    phasing_run_button_->setObjectName("PrimaryButton");
    phasing_run_button_->setCursor(Qt::PointingHandCursor);
    phasing_run_button_->setEnabled(false);
    phasing_actions->addWidget(phasing_run_button_);
    phasing_progress_ = new QProgressBar(phasing_intro);
    phasing_progress_->setFixedWidth(220);
    phasing_progress_->setTextVisible(true);
    phasing_progress_->setVisible(false);
    phasing_actions->addWidget(phasing_progress_);
    phasing_stop_button_ = new QPushButton("Stop", phasing_intro);
    phasing_stop_button_->setToolTip("Stop phasing. Pairs already phased are kept.");
    phasing_stop_button_->setVisible(false);
    phasing_actions->addWidget(phasing_stop_button_);
    phasing_status_ = new QLabel(phasing_intro);
    phasing_status_->setObjectName("MutedLabel");
    phasing_status_->setWordWrap(true);
    phasing_actions->addWidget(phasing_status_, 1);
    phasing_intro_layout->addLayout(phasing_actions);
    phasing_page_layout->addWidget(phasing_intro);

    auto* phasing_results_card = new QFrame(phasing_content);
    phasing_results_card->setObjectName("Card");
    auto* phasing_results_layout = new QVBoxLayout(phasing_results_card);
    phasing_results_layout->setContentsMargins(14, 12, 14, 14);
    phasing_results_layout->setSpacing(8);
    phasing_outdated_label_ = outdated_label(phasing_results_card);
    phasing_results_layout->addWidget(phasing_outdated_label_);
    phasing_results_section_ = new QWidget(phasing_results_card);
    auto* phasing_matrix_layout = new QVBoxLayout(phasing_results_section_);
    phasing_matrix_layout->setContentsMargins(0, 0, 0, 4);
    phasing_matrix_layout->setSpacing(8);
    auto* phasing_results_header = new QHBoxLayout();
    phasing_results_header->addWidget(section_title("Phase by sample", phasing_results_section_));
    phasing_results_header->addStretch(1);
    phasing_matrix_layout->addLayout(phasing_results_header);
    phasing_summary_ = muted_label({}, phasing_results_section_);
    phasing_summary_->setWordWrap(true);
    phasing_matrix_layout->addWidget(phasing_summary_);
    phasing_matrix_ = new QTableWidget(phasing_results_section_);
    phasing_matrix_->setAlternatingRowColors(true);
    phasing_matrix_->setSelectionBehavior(QAbstractItemView::SelectItems);
    phasing_matrix_->setSelectionMode(QAbstractItemView::SingleSelection);
    phasing_matrix_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    phasing_matrix_->setShowGrid(false);
    phasing_matrix_->verticalHeader()->setVisible(false);
    phasing_matrix_->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    phasing_matrix_->setMinimumHeight(80);
    phasing_matrix_layout->addWidget(phasing_matrix_);
    phasing_results_section_->setVisible(false);
    phasing_results_layout->addWidget(phasing_results_section_);
    phasing_title_ = section_title("Molecule-level phasing evidence", phasing_results_card);
    phasing_title_->setVisible(false);
    phasing_results_layout->addWidget(phasing_title_);
    phasing_results_ = new QTableWidget(phasing_results_card);
    phasing_results_->setColumnCount(11);
    phasing_results_->setHorizontalHeaderLabels({"Sample", "BAM", "Gene", "Variant pair", "Distance", "Phase",
        "Informative", "AB", "Ab", "aB", "ab"});
    const QStringList phase_header_tips{"Current or historical sample", "BAM source", "Gene", "Pair evaluated",
        "Distance between variant starts", "Pairwise phase classification", "Independent molecules callable at both loci",
        "ALT / ALT molecules", "ALT / REF molecules", "REF / ALT molecules", "REF / REF molecules"};
    for (int column = 0; column < phase_header_tips.size(); ++column) {
        phasing_results_->horizontalHeaderItem(column)->setToolTip(phase_header_tips[column]);
    }
    phasing_results_->setAlternatingRowColors(true);
    phasing_results_->setSelectionBehavior(QAbstractItemView::SelectRows);
    phasing_results_->setSelectionMode(QAbstractItemView::SingleSelection);
    phasing_results_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    phasing_results_->setShowGrid(false);
    phasing_results_->verticalHeader()->setVisible(false);
    phasing_results_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    phasing_results_->horizontalHeader()->setSectionResizeMode(1, QHeaderView::Fixed);
    phasing_results_->horizontalHeader()->resizeSection(1, 190);
    phasing_results_->horizontalHeader()->setSectionResizeMode(3, QHeaderView::Stretch);
    phasing_results_->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    phasing_results_->setMinimumHeight(100);
    phasing_results_->setVisible(false);
    phasing_results_layout->addWidget(phasing_results_, 1);

    dev_local_phasing_section_ = new QWidget(phasing_results_card);
    auto* dev_local_layout = new QVBoxLayout(dev_local_phasing_section_);
    dev_local_layout->setContentsMargins(0, 12, 0, 4);
    dev_local_layout->setSpacing(8);
    dev_local_layout->addWidget(section_title("Dev local phasing (experimental)", dev_local_phasing_section_));
    dev_local_phasing_summary_ = muted_label(
        "Uses high-confidence rare alleles as positive cis barcodes and high-confidence common markers only to place "
        "pathogenic ALT groups on opposite haplotypes for trans. It does not replace direct molecule-level phasing.",
        dev_local_phasing_section_);
    dev_local_phasing_summary_->setWordWrap(true);
    dev_local_layout->addWidget(dev_local_phasing_summary_);
    dev_local_phasing_results_ = new QTableWidget(dev_local_phasing_section_);
    dev_local_phasing_results_->setColumnCount(9);
    dev_local_phasing_results_->setHorizontalHeaderLabels(
        {"Sample", "BAM", "Gene", "Variant pair", "Dev phase", "Rare markers", "Common markers", "Supported chains", "Example marker chain"});
    const QStringList dev_header_tips{"Current or historical sample", "BAM source", "Gene", "Pair evaluated",
        "Experimental local phase inference", "High-confidence 2–20% non-major alleles used only for positive cis linkage",
        "High-confidence 30–50% biallelic sites used only for opposite-haplotype trans evidence",
        "Marker chains meeting all support and consistency rules", "Shortest supported marker path"};
    for (int column = 0; column < dev_header_tips.size(); ++column) {
        dev_local_phasing_results_->horizontalHeaderItem(column)->setToolTip(dev_header_tips[column]);
    }
    dev_local_phasing_results_->setAlternatingRowColors(true);
    dev_local_phasing_results_->setSelectionBehavior(QAbstractItemView::SelectRows);
    dev_local_phasing_results_->setSelectionMode(QAbstractItemView::SingleSelection);
    dev_local_phasing_results_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    dev_local_phasing_results_->setShowGrid(false);
    dev_local_phasing_results_->verticalHeader()->setVisible(false);
    dev_local_phasing_results_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    dev_local_phasing_results_->horizontalHeader()->setSectionResizeMode(1, QHeaderView::Fixed);
    dev_local_phasing_results_->horizontalHeader()->resizeSection(1, 190);
    dev_local_phasing_results_->horizontalHeader()->setSectionResizeMode(3, QHeaderView::Stretch);
    dev_local_phasing_results_->horizontalHeader()->setSectionResizeMode(8, QHeaderView::Stretch);
    dev_local_phasing_results_->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    dev_local_phasing_results_->setMinimumHeight(100);
    dev_local_layout->addWidget(dev_local_phasing_results_);
    dev_local_phasing_section_->setVisible(false);
    phasing_results_layout->addWidget(dev_local_phasing_section_);
    phasing_empty_label_ = muted_label("Check at least two variants, then click Try phasing.", phasing_results_card);
    phasing_results_layout->addWidget(phasing_empty_label_);
    phasing_page_layout->addWidget(phasing_results_card, 1);

    auto* disease_panel_page = new QScrollArea(tabs_);
    disease_panel_page->setWidgetResizable(true);
    disease_panel_page->setFrameShape(QFrame::NoFrame);
    disease_panel_page->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    auto* disease_panel_content = new QWidget(disease_panel_page);
    disease_panel_content->setObjectName("AppRoot");
    disease_panel_page->setWidget(disease_panel_content);
    auto* disease_page_layout = new QVBoxLayout(disease_panel_content);
    disease_page_layout->setContentsMargins(4, 14, 8, 8);
    disease_page_layout->setSpacing(14);
    auto* disease_intro = new QFrame(disease_panel_content);
    disease_intro->setObjectName("Card");
    auto* disease_intro_layout = new QVBoxLayout(disease_intro);
    disease_intro_layout->setContentsMargins(18, 16, 18, 16);
    disease_intro_layout->addWidget(section_title("Disease panel", disease_intro));
    disease_intro_layout->addWidget(muted_label(
        QString("Checks %1 fixed GRCh37/hg19 hotspots in every prepared BAM. It runs only when you click Run disease panel, "
                "separately from Calculate VAFs. Results are grouped by disease; a hotspot appears in each group it applies to. "
                "Molecule counts use the grouping selected in Settings.").arg(unique_disease_panel_variants().size()),
        disease_intro));
    auto* disease_actions = new QHBoxLayout();
    disease_actions->setSpacing(12);
    disease_panel_run_button_ = new QPushButton("Run disease panel", disease_intro);
    disease_panel_run_button_->setObjectName("PrimaryButton");
    disease_panel_run_button_->setCursor(Qt::PointingHandCursor);
    disease_actions->addWidget(disease_panel_run_button_);
    disease_panel_progress_ = new QProgressBar(disease_intro);
    disease_panel_progress_->setFixedWidth(220);
    disease_panel_progress_->setTextVisible(true);
    disease_panel_progress_->setVisible(false);
    disease_actions->addWidget(disease_panel_progress_);
    disease_panel_stop_button_ = new QPushButton("Stop", disease_intro);
    disease_panel_stop_button_->setToolTip("Stop checking hotspots. Results already found are kept.");
    disease_panel_stop_button_->setVisible(false);
    disease_actions->addWidget(disease_panel_stop_button_);
    disease_panel_status_ = new QLabel(disease_intro);
    disease_panel_status_->setObjectName("MutedLabel");
    disease_panel_status_->setWordWrap(true);
    disease_actions->addWidget(disease_panel_status_, 1);
    disease_intro_layout->addLayout(disease_actions);
    disease_page_layout->addWidget(disease_intro);
    disease_panel_outdated_label_ = outdated_label(disease_panel_content);
    disease_page_layout->addWidget(disease_panel_outdated_label_);
    disease_panel_container_ = new QWidget(disease_panel_content);
    disease_panel_layout_ = new QVBoxLayout(disease_panel_container_);
    disease_panel_layout_->setContentsMargins(0, 0, 0, 0);
    disease_panel_layout_->setSpacing(12);
    disease_panel_layout_->addWidget(muted_label(
        "Add at least one BAM, then click Run disease panel.", disease_panel_container_));
    disease_page_layout->addWidget(disease_panel_container_);
    disease_page_layout->addStretch(1);

    auto* external_page = new QScrollArea(tabs_);
    external_page->setWidgetResizable(true);
    external_page->setFrameShape(QFrame::NoFrame);
    external_page->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
    auto* external_content = new QWidget(external_page);
    external_content->setObjectName("AppRoot");
    external_page->setWidget(external_content);
    auto* external_layout = new QVBoxLayout(external_content);
    external_layout->setContentsMargins(4, 14, 8, 8);
    external_layout->setSpacing(14);

    auto* external_intro = new QFrame(external_content);
    external_intro->setObjectName("Card");
    auto* external_intro_layout = new QVBoxLayout(external_intro);
    external_intro_layout->setContentsMargins(18, 16, 18, 16);
    external_intro_layout->setSpacing(9);
    external_intro_layout->addWidget(section_title("External resources", external_intro));
    external_intro_layout->addWidget(muted_label(
        "Choose one variant and one provider, then open a single deep link. Only the displayed structured identifier is sent; BAM paths, filenames, sample identifiers, comments, and original input text are never included.",
        external_intro));
    auto* external_variant_row = new QHBoxLayout();
    external_variant_row->addWidget(muted_label("Variant", external_intro));
    external_variant_selector_ = new QComboBox(external_intro);
    external_variant_selector_->setMinimumWidth(430);
    external_variant_row->addWidget(external_variant_selector_, 1);
    external_copy_button_ = new QPushButton("Copy identifier", external_intro);
    external_copy_button_->setEnabled(false);
    external_variant_row->addWidget(external_copy_button_);
    external_intro_layout->addLayout(external_variant_row);
    external_variant_identifier_ = muted_label({}, external_intro);
    external_variant_identifier_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    external_intro_layout->addWidget(external_variant_identifier_);
    external_parse_status_ = muted_label({}, external_intro);
    external_intro_layout->addWidget(external_parse_status_);
    external_layout->addWidget(external_intro);

    auto* external_resources_card = new QFrame(external_content);
    external_resources_card->setObjectName("Card");
    auto* external_resources_layout = new QVBoxLayout(external_resources_card);
    external_resources_layout->setContentsMargins(14, 12, 14, 14);
    external_resources_layout->setSpacing(8);
    external_resources_layout->addWidget(section_title("Available links", external_resources_card));
    external_resource_table_ = new QTableWidget(external_resources_card);
    external_resource_table_->setColumnCount(4);
    external_resource_table_->setHorizontalHeaderLabels({"Resource", "Identifier sent", "Purpose", "Availability"});
    external_resource_table_->setAlternatingRowColors(true);
    external_resource_table_->setSelectionBehavior(QAbstractItemView::SelectRows);
    external_resource_table_->setSelectionMode(QAbstractItemView::SingleSelection);
    external_resource_table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    external_resource_table_->setShowGrid(false);
    external_resource_table_->verticalHeader()->setVisible(false);
    external_resource_table_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    external_resource_table_->horizontalHeader()->setSectionResizeMode(2, QHeaderView::Stretch);
    external_resource_table_->setMinimumHeight(300);
    external_resources_layout->addWidget(external_resource_table_, 1);
    auto* external_open_row = new QHBoxLayout();
    external_open_row->addWidget(muted_label(
        "Deep links only — no API credentials, annotation downloads, caching, or stored interpretations.",
        external_resources_card), 1);
    external_open_button_ = new QPushButton("Open selected resource", external_resources_card);
    external_open_button_->setObjectName("PrimaryButton");
    external_open_button_->setEnabled(false);
    external_open_row->addWidget(external_open_button_);
    external_resources_layout->addLayout(external_open_row);
    external_layout->addWidget(external_resources_card, 1);

    auto* settings_page = new QScrollArea(tabs_);
    settings_page->setWidgetResizable(true);
    settings_page->setFrameShape(QFrame::NoFrame);
    auto* settings_content = new QWidget(settings_page);
    settings_content->setObjectName("AppRoot");
    settings_page->setWidget(settings_content);
    auto* settings_layout = new QVBoxLayout(settings_content);
    settings_layout->setContentsMargins(4, 14, 8, 8);
    settings_layout->setSpacing(14);

    auto* evidence_settings_card = new QFrame(settings_content);
    evidence_settings_card->setObjectName("Card");
    auto* evidence_settings_layout = new QVBoxLayout(evidence_settings_card);
    evidence_settings_layout->setContentsMargins(18, 16, 18, 18);
    evidence_settings_layout->setSpacing(12);
    evidence_settings_layout->addWidget(section_title("Evidence calculation", evidence_settings_card));
    evidence_settings_layout->addWidget(muted_label(
        "These settings apply to the next VAF calculation. Changes are saved automatically.", evidence_settings_card));

    auto* quality_controls = new QHBoxLayout();
    quality_controls->addWidget(muted_label("Minimum mapping quality", evidence_settings_card));
    minimum_mapq_ = new QLineEdit(
        QString::number(stored_settings.value("analysis/minimum_mapping_quality", 20).toInt()), evidence_settings_card);
    minimum_mapq_->setMaximumWidth(72);
    minimum_mapq_->setAlignment(Qt::AlignCenter);
    minimum_mapq_->setValidator(new QIntValidator(0, 255, minimum_mapq_));
    quality_controls->addWidget(minimum_mapq_);
    quality_controls->addSpacing(22);
    quality_controls->addWidget(muted_label("Minimum base quality", evidence_settings_card));
    minimum_baseq_ = new QLineEdit(
        QString::number(stored_settings.value("analysis/minimum_base_quality", 20).toInt()), evidence_settings_card);
    minimum_baseq_->setMaximumWidth(72);
    minimum_baseq_->setAlignment(Qt::AlignCenter);
    minimum_baseq_->setValidator(new QIntValidator(0, 255, minimum_baseq_));
    quality_controls->addWidget(minimum_baseq_);
    quality_controls->addStretch(1);
    evidence_settings_layout->addLayout(quality_controls);

    auto* alignment_flags = new QHBoxLayout();
    alignment_flags->addWidget(muted_label("Include alignments marked as", evidence_settings_card));
    include_duplicates_ = new QCheckBox("Duplicates", evidence_settings_card);
    include_duplicates_->setChecked(stored_settings.value("analysis/include_duplicates", false).toBool());
    alignment_flags->addWidget(include_duplicates_);
    include_secondary_ = new QCheckBox("Secondary", evidence_settings_card);
    include_secondary_->setChecked(stored_settings.value("analysis/include_secondary", false).toBool());
    alignment_flags->addWidget(include_secondary_);
    include_supplementary_ = new QCheckBox("Supplementary", evidence_settings_card);
    include_supplementary_->setChecked(stored_settings.value("analysis/include_supplementary", false).toBool());
    alignment_flags->addWidget(include_supplementary_);
    alignment_flags->addStretch(1);
    evidence_settings_layout->addLayout(alignment_flags);

    auto* molecule_controls = new QHBoxLayout();
    molecule_controls->addWidget(muted_label("Molecule grouping", evidence_settings_card));
    molecule_mode_ = new QComboBox(evidence_settings_card);
    molecule_mode_->addItem("Paired fragments (read name)", static_cast<int>(MoleculeMode::raw_reads));
    molecule_mode_->addItem("Auto-detect MI / RX / UB", static_cast<int>(MoleculeMode::auto_detect));
    molecule_mode_->addItem("Specific BAM tag", static_cast<int>(MoleculeMode::selected_tag));
    const auto stored_molecule_mode = stored_settings.value(
        "analysis/molecule_mode", static_cast<int>(MoleculeMode::raw_reads)).toInt();
    const auto molecule_mode_index = molecule_mode_->findData(stored_molecule_mode);
    molecule_mode_->setCurrentIndex(molecule_mode_index < 0 ? 0 : molecule_mode_index);
    molecule_controls->addWidget(molecule_mode_);
    molecule_controls->addSpacing(12);
    molecule_controls->addWidget(muted_label("Tag", evidence_settings_card));
    molecule_tag_ = new QLineEdit(stored_settings.value("analysis/molecule_tag", "MI").toString(),
                                  evidence_settings_card);
    molecule_tag_->setPlaceholderText("MI");
    molecule_tag_->setMaxLength(2);
    molecule_tag_->setToolTip("The BAM tag exactly as in the file: MI and mi are different tags.");
    molecule_tag_->setMaximumWidth(64);
    molecule_tag_->setAlignment(Qt::AlignCenter);
    molecule_tag_->setEnabled(molecule_mode_->currentData().toInt() == static_cast<int>(MoleculeMode::selected_tag));
    molecule_controls->addWidget(molecule_tag_);
    molecule_controls->addStretch(1);
    evidence_settings_layout->addLayout(molecule_controls);
    evidence_settings_layout->addWidget(muted_label(
        "Auto-detect uses MI, RX, or UB when at least 90% of callable alignments carry the tag; otherwise reads are grouped into paired fragments.",
        evidence_settings_card));
    auto* skip_controls = new QHBoxLayout();
    skip_historical_ = new QCheckBox(
        "For current-only variants, skip historical BAMs when the current BAM has fewer than", evidence_settings_card);
    skip_historical_->setChecked(stored_settings.value("analysis/skip_historical_low_current", true).toBool());
    skip_controls->addWidget(skip_historical_);
    skip_historical_molecules_ = new QLineEdit(
        QString::number(stored_settings.value("analysis/skip_historical_minimum_molecules", 4).toInt()), evidence_settings_card);
    skip_historical_molecules_->setValidator(new QIntValidator(1, 1000000, skip_historical_molecules_));
    skip_historical_molecules_->setAlignment(Qt::AlignCenter);
    skip_historical_molecules_->setMaximumWidth(64);
    skip_historical_molecules_->setEnabled(skip_historical_->isChecked());
    skip_controls->addWidget(skip_historical_molecules_);
    skip_controls->addWidget(muted_label("ALT molecules", evidence_settings_card));
    skip_controls->addStretch(1);
    evidence_settings_layout->addLayout(skip_controls);
    evidence_settings_layout->addWidget(muted_label(
        "The current BAM is checked first; historical BAMs are looked up only when it has enough ALT molecules. "
        "Needs a current BAM. Turn off to look up every BAM for every variant.",
        evidence_settings_card));
    auto* phasing_controls = new QHBoxLayout();
    phasing_controls->addWidget(muted_label("Minimum phase-supporting molecules", evidence_settings_card));
    minimum_phasing_support_ = new QLineEdit(
        QString::number(stored_settings.value("analysis/minimum_phasing_support", 2).toInt()), evidence_settings_card);
    minimum_phasing_support_->setValidator(new QIntValidator(1, 1000000, minimum_phasing_support_));
    minimum_phasing_support_->setAlignment(Qt::AlignCenter);
    minimum_phasing_support_->setMaximumWidth(72);
    phasing_controls->addWidget(minimum_phasing_support_);
    phasing_controls->addSpacing(22);
    phasing_controls->addWidget(muted_label("Maximum conflicting molecules", evidence_settings_card));
    maximum_phasing_conflict_percent_ = new QLineEdit(
        QString::number(stored_settings.value("analysis/maximum_phasing_conflict_percent", 10.0).toDouble(), 'g', 4),
        evidence_settings_card);
    maximum_phasing_conflict_percent_->setValidator(
        new QDoubleValidator(0.0, 100.0, 3, maximum_phasing_conflict_percent_));
    maximum_phasing_conflict_percent_->setAlignment(Qt::AlignCenter);
    maximum_phasing_conflict_percent_->setMaximumWidth(72);
    phasing_controls->addWidget(maximum_phasing_conflict_percent_);
    phasing_controls->addWidget(muted_label("%", evidence_settings_card));
    phasing_controls->addStretch(1);
    evidence_settings_layout->addLayout(phasing_controls);
    evidence_settings_layout->addWidget(muted_label(
        "Used by the Phasing tab, which phases only the variants you check there. Cis requires ALT/ALT support; trans requires reciprocal ALT/REF and REF/ALT support.",
        evidence_settings_card));
    settings_layout->addWidget(evidence_settings_card);

    auto* receiver_card = new QFrame(settings_content);
    receiver_card->setObjectName("Card");
    auto* receiver_layout = new QVBoxLayout(receiver_card);
    receiver_layout->setContentsMargins(18, 16, 18, 18);
    receiver_layout->setSpacing(10);
    receiver_layout->addWidget(section_title("IGV command relay", receiver_card));
    receiver_layout->addWidget(muted_label(
        "BAM Seek listens only on localhost, records broadcast commands below, and forwards their bytes unchanged to IGV.",
        receiver_card));
    auto* receiver_controls = new QHBoxLayout();
    receiver_enabled_ = new QCheckBox("Receiver enabled", receiver_card);
    receiver_enabled_->setChecked(stored_settings.value("receiver/enabled", true).toBool());
    receiver_port_ = new QLineEdit(
        QString::number(stored_settings.value("receiver/listen_port", 60151).toInt()), receiver_card);
    receiver_port_->setValidator(new QIntValidator(1, 65535, receiver_port_));
    receiver_port_->setAlignment(Qt::AlignCenter);
    receiver_port_->setMaximumWidth(82);
    upstream_port_ = new QLineEdit(
        QString::number(stored_settings.value("receiver/igv_port", 60152).toInt()), receiver_card);
    upstream_port_->setValidator(new QIntValidator(1, 65535, upstream_port_));
    upstream_port_->setAlignment(Qt::AlignCenter);
    upstream_port_->setMaximumWidth(82);
    auto* apply_receiver_ports = new QPushButton("Apply ports", receiver_card);
    receiver_status_ = new QLabel(receiver_card);
    receiver_status_->setObjectName("MutedLabel");
    receiver_controls->addWidget(receiver_enabled_);
    receiver_controls->addSpacing(16);
    receiver_controls->addWidget(muted_label("Receive on 127.0.0.1", receiver_card));
    receiver_controls->addWidget(receiver_port_);
    receiver_controls->addSpacing(16);
    receiver_controls->addWidget(muted_label("Send to IGV on 127.0.0.1", receiver_card));
    receiver_controls->addWidget(upstream_port_);
    receiver_controls->addSpacing(16);
    receiver_controls->addWidget(apply_receiver_ports);
    receiver_controls->addStretch(1);
    receiver_layout->addLayout(receiver_controls);
    receiver_layout->addWidget(receiver_status_);
    receiver_layout->addWidget(muted_label("Broadcast activity", receiver_card));
    broadcast_text_ = new QPlainTextEdit(receiver_card);
    broadcast_text_->setReadOnly(true);
    broadcast_text_->setPlaceholderText("Received /load and /goto commands will appear here…");
    broadcast_text_->setMinimumHeight(240);
    receiver_layout->addWidget(broadcast_text_, 1);
    settings_layout->addWidget(receiver_card, 1);

    auto* about_card = new QFrame(settings_content);
    about_card->setObjectName("Card");
    auto* about_layout = new QVBoxLayout(about_card);
    about_layout->setContentsMargins(18, 16, 18, 16);
    about_layout->setSpacing(6);
    about_layout->addWidget(section_title("About", about_card));
    auto* about_text = muted_label(QString("BAM Seek %1 · Quick review tools for BAM files (GRCh37/hg19).\n"
                                           "Built with Qt %2 and igv-cpp. BAM data is never uploaded.\n\n"
                                           "Muhammad Shamim · msshamim@pm.me · MIT License.\n"
                                           "Code was written with the use of AI coding assistants (Claude, OpenAI).")
                                       .arg(BAM_SEEK_VERSION, QString::fromLatin1(qVersion())),
                                   about_card);
    about_text->setWordWrap(true);
    about_text->setTextInteractionFlags(Qt::TextSelectableByMouse);
    about_layout->addWidget(about_text);
    settings_layout->addWidget(about_card);

    auto* visualization_page = new QWidget(tabs_);
    visualization_page->setObjectName("AppRoot");
    auto* visualization_layout = new QVBoxLayout(visualization_page);
    visualization_layout->setContentsMargins(0, 0, 0, 0);
    visualization_layout->setSpacing(0);
    visualization_ = new VisualizationPanel(visualization_page);
    visualization_layout->addWidget(visualization_);

    tabs_->addTab(analysis_page, "VAF workspace");
    tabs_->addTab(disease_panel_page, "Disease panel");
    tabs_->addTab(phasing_page, "Phasing");
    visualization_tab_index_ = tabs_->addTab(visualization_page, "Visualization");
    external_tab_index_ = tabs_->addTab(external_page, "External resources");
    settings_tab_index_ = tabs_->addTab(settings_page, "Settings");
    root_layout->addWidget(tabs_);
    setCentralWidget(root);

    connect(browse_bam, &QPushButton::clicked, this, [this] { choose_bams(); });
    connect(load_bams_button_, &QPushButton::clicked, this, [this] { load_bams(); });
    connect(remove_bams_button_, &QPushButton::clicked, this, [this] { remove_selected_bams(); });
    connect(clear_bams_button_, &QPushButton::clicked, this, [this] { clear_loaded_bams(); });
    connect(loaded_bams_, &QListWidget::itemSelectionChanged, this, [this] {
        remove_bams_button_->setEnabled(!busy() && !loaded_bams_->selectedItems().isEmpty());
    });
    connect(loaded_bams_, &QListWidget::itemChanged, this, [this](QListWidgetItem* item) { set_current_bam(item); });
    connect(run_button_, &QPushButton::clicked, this, [this] { run_queries(); });
    connect(disease_panel_run_button_, &QPushButton::clicked, this, [this] { run_disease_panel(); });
    connect(stop_button_, &QPushButton::clicked, this, [this] { stop_run(); });
    connect(disease_panel_stop_button_, &QPushButton::clicked, this, [this] { stop_run(); });
    connect(phasing_run_button_, &QPushButton::clicked, this, [this] { run_phasing(); });
    connect(phasing_stop_button_, &QPushButton::clicked, this, [this] { stop_run(); });
    connect(phasing_clear_selection_, &QPushButton::clicked, this, [this] {
        for (auto& choice : phasing_choices_) choice.box->setChecked(false);
    });
    connect(phasing_select_same_gene_, &QPushButton::clicked, this, [this] {
        std::map<std::string, int> per_gene;
        for (const auto& choice : phasing_choices_) {
            if (!choice.query.gene.empty()) ++per_gene[normalized_gene(choice.query.gene)];
        }
        for (auto& choice : phasing_choices_) {
            if (!choice.query.gene.empty() && per_gene[normalized_gene(choice.query.gene)] >= 2) choice.box->setChecked(true);
        }
    });
    connect(copy_summary_button_, &QPushButton::clicked, this, [this] { copy_summary(); });
    // Clearing through a cursor keeps the edit undoable, unlike QPlainTextEdit::clear().
    const auto clear_box = [](QPlainTextEdit* box) {
        QTextCursor cursor(box->document());
        cursor.select(QTextCursor::Document);
        cursor.removeSelectedText();
    };
    connect(clear_current_button_, &QPushButton::clicked, this, [this, clear_box] { clear_box(current_query_text_); });
    connect(clear_historical_button_, &QPushButton::clicked, this, [this, clear_box] { clear_box(historical_query_text_); });
    connect(current_query_text_, &QPlainTextEdit::textChanged, this, [this] { update_clear_variant_buttons(); });
    connect(historical_query_text_, &QPlainTextEdit::textChanged, this, [this] { update_clear_variant_buttons(); });
    update_clear_variant_buttons();
    connect(current_query_text_, &QPlainTextEdit::textChanged, this, [this] {
        refresh_edited_variants();
    });
    connect(historical_query_text_, &QPlainTextEdit::textChanged, this, [this] {
        refresh_edited_variants();
    });
    connect(tabs_, &QTabWidget::currentChanged, this, [this](const int index) {
        if (index == visualization_tab_index_) {
            update_viewer_state();
            visualization_->activate();
        }
    });
    connect(external_variant_selector_, &QComboBox::currentIndexChanged, this, [this](const int) {
        refresh_external_resource_rows();
    });
    connect(external_resource_table_, &QTableWidget::itemSelectionChanged, this, [this] {
        const auto row = external_resource_table_->currentRow();
        if (row < 0 || external_variant_selector_->currentIndex() < 0) {
            external_open_button_->setEnabled(false);
            return;
        }
        const auto links = external_resource_links(
            external_variants_[static_cast<std::size_t>(external_variant_selector_->currentIndex())]);
        external_open_button_->setEnabled(static_cast<std::size_t>(row) < links.size() && links[static_cast<std::size_t>(row)].enabled);
    });
    connect(external_copy_button_, &QPushButton::clicked, this, [this] {
        const auto index = external_variant_selector_->currentIndex();
        if (index < 0) return;
        QApplication::clipboard()->setText(QString::fromStdString(
            external_variant_identifier(external_variants_[static_cast<std::size_t>(index)])));
        status_->setText("Copied structured variant identifier.");
    });
    connect(external_open_button_, &QPushButton::clicked, this, [this] {
        const auto variant_index = external_variant_selector_->currentIndex();
        const auto resource_index = external_resource_table_->currentRow();
        if (variant_index < 0 || resource_index < 0) return;
        const auto links = external_resource_links(external_variants_[static_cast<std::size_t>(variant_index)]);
        if (static_cast<std::size_t>(resource_index) >= links.size()) return;
        const auto& link = links[static_cast<std::size_t>(resource_index)];
        if (!link.enabled || link.url.empty()) return;
        if (!QDesktopServices::openUrl(QUrl(QString::fromStdString(link.url)))) {
            QMessageBox::warning(this, "Unable to open browser",
                "The default system browser could not open the selected external resource.");
        } else {
            status_->setText("Opened one " + QString::fromStdString(link.provider) + " variant link.");
        }
    });
    connect(theme_button_, &QPushButton::clicked, this, [this] { toggle_theme(); });
    connect(&bam_load_watcher_, &QFutureWatcher<BamLoadBatch>::finished, this, [this] { bams_loaded(); });
    connect(&watcher_, &QFutureWatcher<MultiBamBatch>::finished, this, [this] { show_results(); });

    const auto save_analysis = [this] { save_analysis_settings(); };
    connect(minimum_mapq_, &QLineEdit::editingFinished, this, save_analysis);
    connect(minimum_baseq_, &QLineEdit::editingFinished, this, save_analysis);
    connect(minimum_phasing_support_, &QLineEdit::editingFinished, this, save_analysis);
    connect(maximum_phasing_conflict_percent_, &QLineEdit::editingFinished, this, save_analysis);
    connect(skip_historical_molecules_, &QLineEdit::editingFinished, this, save_analysis);
    connect(skip_historical_, &QCheckBox::toggled, this, [this](const bool checked) {
        skip_historical_molecules_->setEnabled(checked);
        save_analysis_settings();
    });
    connect(include_duplicates_, &QCheckBox::toggled, this, save_analysis);
    connect(include_secondary_, &QCheckBox::toggled, this, save_analysis);
    connect(include_supplementary_, &QCheckBox::toggled, this, save_analysis);
    connect(molecule_mode_, &QComboBox::currentIndexChanged, this, [this](const int) {
        molecule_tag_->setEnabled(molecule_mode_->currentData().toInt() == static_cast<int>(MoleculeMode::selected_tag));
        save_analysis_settings();
    });
    connect(molecule_tag_, &QLineEdit::editingFinished, this, [this] {
        molecule_tag_->setText(molecule_tag_->text().trimmed());
        save_analysis_settings();
    });
    // The results on screen stay, with a note, when a setting behind them changes.
    const auto settings_edited = [this] {
        refresh_outdated_notes();
        refresh_narrative();
    };
    for (auto* box : {minimum_mapq_, minimum_baseq_, minimum_phasing_support_, maximum_phasing_conflict_percent_, molecule_tag_}) {
        connect(box, &QLineEdit::textChanged, this, settings_edited);
    }
    for (auto* box : {include_duplicates_, include_secondary_, include_supplementary_}) {
        connect(box, &QCheckBox::toggled, this, settings_edited);
    }
    connect(molecule_mode_, &QComboBox::currentIndexChanged, this, settings_edited);
    render_external_resources();
    refresh_phasing_variants();

    command_receiver_ = new IgvCommandReceiver(this);
    connect(receiver_enabled_, &QCheckBox::toggled, this, [this](const bool enabled) { set_receiver_enabled(enabled); });
    connect(apply_receiver_ports, &QPushButton::clicked, this,
        [this] { set_receiver_enabled(receiver_enabled_->isChecked()); });
    connect(command_receiver_, &IgvCommandReceiver::request_received, this, [this](const QString& description) {
        append_received_command(description);
    });
    connect(command_receiver_, &IgvCommandReceiver::bam_load_requested, this,
        [this](const QStringList& paths) { enqueue_received_bams(paths); });
    connect(command_receiver_, &IgvCommandReceiver::listening_changed, this,
        [this](const bool listening, const quint16 port, const QString& error) {
            receiver_status_->setText(listening
                ? QString("Listening on 127.0.0.1:%1 → IGV 127.0.0.1:%2").arg(port).arg(upstream_port_->text())
                                                : (error.isEmpty() ? "Receiver stopped" : "Unavailable · " + error));
        });
    connect(command_receiver_, &IgvCommandReceiver::forwarding_changed, this,
        [this](const bool connected, const quint16 port, const QString& error) {
            if (connected) {
                receiver_status_->setText(QString("Listening on 127.0.0.1:%1 → IGV 127.0.0.1:%2")
                    .arg(command_receiver_->port()).arg(port));
            } else {
                receiver_status_->setText(QString("Listening on 127.0.0.1:%1 · IGV 127.0.0.1:%2 unavailable")
                    .arg(command_receiver_->port()).arg(port));
                append_received_command(QString("IGV forwarding failed on 127.0.0.1:%1\n%2").arg(port).arg(error));
            }
        });
    set_receiver_enabled(receiver_enabled_->isChecked());
}

MainWindow::~MainWindow() = default;

bool MainWindow::busy() const {
    return bam_load_watcher_.isRunning() || watcher_.isRunning();
}

void MainWindow::toggle_theme() {
    dark_mode_ = !dark_mode_;
    QSettings().setValue("appearance/dark_mode", dark_mode_);
    apply_theme();
}

void MainWindow::apply_theme() {
#if QT_VERSION >= QT_VERSION_CHECK(6, 8, 0)
    // Title bar, file dialogs and other native parts.
    QGuiApplication::styleHints()->setColorScheme(dark_mode_ ? Qt::ColorScheme::Dark : Qt::ColorScheme::Light);
#endif
    QApplication::setPalette(theme_palette(dark_mode_));
    setStyleSheet(premium_style(dark_mode_));
    if (theme_button_ != nullptr) {
        theme_button_->setText(dark_mode_ ? "Light" : "Dark");
        theme_button_->setToolTip(dark_mode_ ? "Switch to light mode" : "Switch to dark mode");
    }
    apply_theme_colors();
}

// Colours set per item or painted by hand, which the stylesheet cannot reach.
// Cheap, so it runs whenever results change; re-applying the stylesheet would
// restyle every widget in the window.
void MainWindow::apply_theme_colors() {
    if (visualization_ != nullptr) visualization_->set_dark(dark_mode_);
    if (loaded_bams_ != nullptr) {
        const QColor current_color(dark_mode_ ? "#c8c1ff" : "#5541c8");
        const QColor historical_color(dark_mode_ ? "#8fddd2" : "#087568");
        for (int row = 0; row < loaded_bams_->count(); ++row) {
            auto* item = loaded_bams_->item(row);
            item->setForeground(item->checkState() == Qt::Checked ? current_color : historical_color);
        }
    }
    if (variant_results_view_ != nullptr) {
        for (auto* bar : variant_results_view_->findChildren<VafBar*>()) bar->set_dark(dark_mode_);
    }
    if (disease_panel_container_ != nullptr) {
        for (auto* bar : disease_panel_container_->findChildren<VafBar*>()) bar->set_dark(dark_mode_);
    }
    if (!result_tables_.empty()) {
        const QColor accent(dark_mode_ ? "#b8adff" : "#5b48d6");
        const QColor current_color(dark_mode_ ? "#c9c2ff" : "#563fd1");
        const QColor historical_color(dark_mode_ ? "#ffd18a" : "#9a5b05");
        const QColor both_color(dark_mode_ ? "#88e1d4" : "#087568");
        const QColor current_background(dark_mode_ ? "#28224e" : "#efedff");
        const QColor historical_background(dark_mode_ ? "#392710" : "#fff4db");
        const QColor both_background(dark_mode_ ? "#102f31" : "#e5f7f4");
        for (auto* table : result_tables_) {
            for (int row = 0; row < table->rowCount(); ++row) {
                if (table->item(row, 0) != nullptr) {
                    const auto origin = static_cast<VariantOrigin>(table->item(row, 0)->data(Qt::UserRole).toInt());
                    table->item(row, 0)->setForeground(origin == VariantOrigin::current ? current_color
                        : origin == VariantOrigin::historical ? historical_color : both_color);
                    table->item(row, 0)->setBackground(origin == VariantOrigin::current ? current_background
                        : origin == VariantOrigin::historical ? historical_background : both_background);
                }
                if (table->item(row, 5) != nullptr) table->item(row, 5)->setForeground(accent);
                if (table->item(row, 8) != nullptr) table->item(row, 8)->setForeground(accent);
                if (table->item(row, 1) != nullptr && no_call_keys_.contains(table->item(row, 1)->data(Qt::UserRole).toString())) {
                    const QColor dimmed(dark_mode_ ? "#7a869c" : "#737e90");
                    for (int column = 0; column < table->columnCount(); ++column) {
                        if (auto* item = table->item(row, column)) item->setForeground(dimmed);
                    }
                }
            }
        }
    }
    if (phasing_results_ != nullptr) {
        const QColor accent(dark_mode_ ? "#b8adff" : "#5b48d6");
        const QColor current_color(dark_mode_ ? "#c8c1ff" : "#5541c8");
        const QColor historical_color(dark_mode_ ? "#8fddd2" : "#087568");
        for (int row = 0; row < phasing_results_->rowCount(); ++row) {
            if (phasing_results_->item(row, 0) != nullptr) {
                phasing_results_->item(row, 0)->setForeground(
                    phasing_results_->item(row, 0)->data(Qt::UserRole).toBool() ? current_color : historical_color);
            }
            if (phasing_results_->item(row, 5) != nullptr) phasing_results_->item(row, 5)->setForeground(accent);
        }
    }
    if (phasing_matrix_ != nullptr) {
        const QColor cis_color(dark_mode_ ? "#88e1d4" : "#087568");
        const QColor trans_color(dark_mode_ ? "#c9c2ff" : "#563fd1");
        const QColor unresolved_color(dark_mode_ ? "#ffd18a" : "#9a5b05");
        const QColor unphaseable_color(dark_mode_ ? "#f1a5ad" : "#c24155");
        for (int row = 0; row < phasing_matrix_->rowCount(); ++row) {
            for (int column = 0; column < phasing_matrix_->columnCount(); ++column) {
                auto* item = phasing_matrix_->item(row, column);
                if (item == nullptr || !item->data(Qt::UserRole).isValid()) continue;
                const auto classification = static_cast<PhaseClassification>(item->data(Qt::UserRole).toInt());
                item->setForeground(classification == PhaseClassification::cis ? cis_color
                    : classification == PhaseClassification::trans ? trans_color
                    : classification == PhaseClassification::indeterminate ? unresolved_color : unphaseable_color);
            }
        }
    }
    if (dev_local_phasing_results_ != nullptr) {
        const QColor current_color(dark_mode_ ? "#c8c1ff" : "#5541c8");
        const QColor historical_color(dark_mode_ ? "#8fddd2" : "#087568");
        const QColor cis_color(dark_mode_ ? "#88e1d4" : "#087568");
        const QColor trans_color(dark_mode_ ? "#c9c2ff" : "#563fd1");
        const QColor unresolved_color(dark_mode_ ? "#ffd18a" : "#9a5b05");
        for (int row = 0; row < dev_local_phasing_results_->rowCount(); ++row) {
            if (auto* sample = dev_local_phasing_results_->item(row, 0)) {
                sample->setForeground(sample->data(Qt::UserRole).toBool() ? current_color : historical_color);
            }
            if (auto* phase = dev_local_phasing_results_->item(row, 4)) {
                const auto classification = static_cast<DevLocalPhaseClassification>(phase->data(Qt::UserRole).toInt());
                phase->setForeground(classification == DevLocalPhaseClassification::cis ? cis_color
                    : classification == DevLocalPhaseClassification::trans ? trans_color : unresolved_color);
            }
        }
    }
}

void MainWindow::set_receiver_enabled(const bool enabled) {
    QSettings settings;
    settings.setValue("receiver/enabled", enabled);
    if (!enabled) {
        if (receiver_port_->hasAcceptableInput() && upstream_port_->hasAcceptableInput()
            && receiver_port_->text().toUShort() != upstream_port_->text().toUShort()) {
            settings.setValue("receiver/listen_port", receiver_port_->text().toUShort());
            settings.setValue("receiver/igv_port", upstream_port_->text().toUShort());
        }
        command_receiver_->close();
        receiver_status_->setText("Receiver stopped");
        return;
    }
    if (!receiver_port_->hasAcceptableInput() || !upstream_port_->hasAcceptableInput()) {
        receiver_status_->setText("Port changes not applied: enter receiving and IGV ports from 1 to 65535.");
        return;
    }
    const auto receive_port = receiver_port_->text().toUShort();
    const auto send_port = upstream_port_->text().toUShort();
    if (receive_port == send_port) {
        receiver_status_->setText("Port changes not applied: receiving and IGV ports must be different.");
        return;
    }
    settings.setValue("receiver/listen_port", receive_port);
    settings.setValue("receiver/igv_port", send_port);
    (void)command_receiver_->listen(receive_port, send_port);
}

void MainWindow::save_analysis_settings() {
    QSettings settings;
    if (minimum_mapq_->hasAcceptableInput()) {
        settings.setValue("analysis/minimum_mapping_quality", minimum_mapq_->text().toInt());
    }
    if (minimum_baseq_->hasAcceptableInput()) {
        settings.setValue("analysis/minimum_base_quality", minimum_baseq_->text().toInt());
    }
    if (minimum_phasing_support_->hasAcceptableInput()) {
        settings.setValue("analysis/minimum_phasing_support", minimum_phasing_support_->text().toInt());
    }
    if (maximum_phasing_conflict_percent_->hasAcceptableInput()) {
        settings.setValue("analysis/maximum_phasing_conflict_percent", maximum_phasing_conflict_percent_->text().toDouble());
    }
    settings.setValue("analysis/include_duplicates", include_duplicates_->isChecked());
    settings.setValue("analysis/include_secondary", include_secondary_->isChecked());
    settings.setValue("analysis/include_supplementary", include_supplementary_->isChecked());
    settings.setValue("analysis/molecule_mode", molecule_mode_->currentData().toInt());
    settings.setValue("analysis/molecule_tag", molecule_tag_->text().trimmed());
    settings.setValue("analysis/skip_historical_low_current", skip_historical_->isChecked());
    if (skip_historical_molecules_->hasAcceptableInput()) {
        settings.setValue("analysis/skip_historical_minimum_molecules", skip_historical_molecules_->text().toInt());
    }
    schedule_viewer_update();
}

void MainWindow::append_received_command(const QString& description) {
    auto cursor = broadcast_text_->textCursor();
    cursor.movePosition(QTextCursor::End);
    if (!broadcast_text_->document()->isEmpty()) cursor.insertText("\n\n");
    cursor.insertText(QDateTime::currentDateTime().toString(Qt::ISODate) + "\n" + description);
    broadcast_text_->setTextCursor(cursor);
    broadcast_text_->ensureCursorVisible();
}

void MainWindow::dragEnterEvent(QDragEnterEvent* event) {
    if (event->mimeData()->hasUrls()) event->acceptProposedAction();
}

void MainWindow::dropEvent(QDropEvent* event) {
    QStringList bams;
    for (const auto& url : event->mimeData()->urls()) {
        if (url.isLocalFile() && url.toLocalFile().endsWith(".bam", Qt::CaseInsensitive)) bams.append(url.toLocalFile());
        else if (url.scheme() == "https") bams.append(url.toString());
    }
    if (bams.isEmpty()) return;
    append_resource_lines(bam_path_, bams);
    tabs_->setCurrentIndex(0);
    status_->setText(QString("%1 BAM source(s) ready to add.").arg(bams.size()));
    event->acceptProposedAction();
}

void MainWindow::choose_bams() {
    const auto files = QFileDialog::getOpenFileNames(this, "Choose BAM files", {}, "BAM files (*.bam)");
    if (!files.isEmpty()) append_resource_lines(bam_path_, files);
}

void MainWindow::load_bams() {
    if (busy()) return;
    const auto pending = nonempty_lines(bam_path_);
    if (pending.isEmpty()) {
        QMessageBox::information(this, "No BAM sources", "Add local BAM paths or HTTPS BAM URLs first.");
        return;
    }
    start_bam_preparation(pending, true);
}

void MainWindow::start_bam_preparation(const QStringList& pending, const bool clear_manual_input) {
    if (busy() || pending.isEmpty()) return;

    QStringList candidates;
    QStringList candidate_indexes;
    QStringList issues;
    for (const auto& bam : pending) {
        const bool remote = bam.startsWith("https://");
        const QUrl remote_url(bam);
        if ((bam.contains("://") && !remote)
            || (remote && (!remote_url.isValid() || remote_url.host().isEmpty()))
            || (!remote && !bam.endsWith(".bam", Qt::CaseInsensitive))) {
            issues.append(sanitized_resource_uri(bam) + ": expected a local .bam path or valid HTTPS BAM URL.");
            continue;
        }
        if (!remote && (!QFileInfo(bam).exists() || !QFileInfo(bam).isFile())) {
            issues.append(bam + ": BAM file not found.");
            continue;
        }
        const auto index = remote ? QString{} : index_path_for(bam);
        if (!remote && index.isEmpty()) {
            issues.append(resource_label(bam) + ": no adjacent .bai or .csi index was found.");
            continue;
        }
        if (lists_resource(loaded_bam_paths_, bam) || lists_resource(candidates, bam)) {
            issues.append(sanitized_resource_uri(bam) + ": this file is already in the BAM panel.");
            continue;
        }
        candidates.append(bam);
        candidate_indexes.append(index);
    }
    if (candidates.isEmpty()) {
        QMessageBox::warning(this, "No BAMs added", issues.join('\n'));
        return;
    }

    bam_path_->setEnabled(false);
    load_bams_button_->setEnabled(false);
    run_button_->setEnabled(false);
    remove_bams_button_->setEnabled(false);
    clear_bams_button_->setEnabled(false);
    loaded_bams_->setEnabled(false);
    clear_bam_input_after_load_ = clear_manual_input;
    preparing_bam_paths_ = candidates;
    status_->setText(QString("Preparing %1 BAM source(s) in the background…").arg(candidates.size()));
    bam_load_watcher_.setFuture(QtConcurrent::run([candidates, candidate_indexes, issues = std::move(issues)]() mutable {
        BamLoadBatch loaded;
        loaded.issues = std::move(issues);
        // Open every BAM (header and index) at once, then keep the input order.
        struct Opened {
            std::shared_ptr<EvidenceEngine> engine;
            QString issue;
        };
        std::vector<Opened> opened(static_cast<std::size_t>(candidates.size()));
        std::vector<qsizetype> order(opened.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = static_cast<qsizetype>(i);
        QThreadPool pool;
        pool.setMaxThreadCount(std::clamp(QThread::idealThreadCount(), 1, 8));
        QtConcurrent::blockingMap(&pool, order, [&](const qsizetype i) {
            // Not operator[]: it can detach the shared lists, which is a data race here.
            const auto& bam = candidates.at(i);
            const auto& index = candidate_indexes.at(i);
            auto& slot = opened[static_cast<std::size_t>(i)];
            try {
                igv::Resource resource{.uri = bam.toStdString()};
                if (!index.isEmpty()) resource.index_uri = index.toStdString();
                slot.engine = std::make_shared<EvidenceEngine>(std::move(resource));
            } catch (const std::exception& error) {
                slot.issue = resource_label(bam) + ": " + QString::fromStdString(sanitized_error(error.what(), bam));
            }
        });
        for (qsizetype i = 0; i < candidates.size(); ++i) {
            auto& slot = opened[static_cast<std::size_t>(i)];
            if (!slot.engine) {
                loaded.issues.append(slot.issue);
                continue;
            }
            loaded.bams.append(candidates[i]);
            loaded.indexes.append(candidate_indexes[i]);
            loaded.engines.push_back(std::move(slot.engine));
        }
        return loaded;
    }));
}

void MainWindow::bams_loaded() {
    const auto loaded = bam_load_watcher_.result();
    preparing_bam_paths_.clear();
    for (qsizetype i = 0; i < loaded.bams.size(); ++i) {
        loaded_bam_paths_.append(loaded.bams[i]);
        loaded_index_paths_.append(loaded.indexes[i]);
        loaded_engines_.push_back(loaded.engines[static_cast<std::size_t>(i)]);
    }
    // A BAM opened from IGV can arrive at any time, so finished results stay.
    const bool keep_results = !clear_bam_input_after_load_ && has_results();
    if (!loaded.bams.isEmpty() && !keep_results) {
        if (clear_bam_input_after_load_) bam_path_->clear();
        clear_results();
    }
    bam_path_->setEnabled(true);
    load_bams_button_->setEnabled(true);
    run_button_->setEnabled(true);
    loaded_bams_->setEnabled(true);
    refresh_loaded_bams();
    // A new BAM with the same file name changes how the others are labeled.
    if (keep_results) render_all_results();
    status_->setText(QString("%1 BAM(s) ready. ").arg(loaded_bam_paths_.size())
        + (keep_results ? "Existing results kept; run again to include every BAM." : "No VAF calculation has run yet."));
    if (!loaded.issues.isEmpty()) QMessageBox::warning(this, "BAM preparation notes", loaded.issues.join('\n'));
    clear_bam_input_after_load_ = false;
    if (!queued_receiver_bams_.isEmpty()) {
        QTimer::singleShot(0, this, [this] { load_queued_receiver_bams(); });
    }
}

void MainWindow::enqueue_received_bams(const QStringList& paths) {
    for (auto path : paths) {
        path = path.trimmed();
        if (path.isEmpty() || lists_resource(loaded_bam_paths_, path) || lists_resource(preparing_bam_paths_, path)
            || lists_resource(queued_receiver_bams_, path)) continue;
        queued_receiver_bams_.append(path);
    }
    if (queued_receiver_bams_.isEmpty()) return;
    if (busy()) {
        status_->setText(QString("%1 receiver BAM(s) queued for preparation.").arg(queued_receiver_bams_.size()));
        return;
    }
    load_queued_receiver_bams();
}

void MainWindow::load_queued_receiver_bams() {
    if (busy() || queued_receiver_bams_.isEmpty()) return;
    const auto pending = queued_receiver_bams_;
    queued_receiver_bams_.clear();
    start_bam_preparation(pending, false);
}

void MainWindow::remove_selected_bams() {
    if (busy()) return;
    QList<int> rows;
    for (auto* item : loaded_bams_->selectedItems()) rows.append(loaded_bams_->row(item));
    std::sort(rows.begin(), rows.end(), std::greater<>());
    rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
    for (const int row : rows) {
        evidence_cache_.erase(loaded_bam_paths_[row].toStdString());
        if (loaded_bam_paths_[row] == current_bam_path_) current_bam_path_.clear();
        loaded_bam_paths_.removeAt(row);
        loaded_index_paths_.removeAt(row);
        loaded_engines_.erase(loaded_engines_.begin() + row);
    }
    clear_results();
    refresh_loaded_bams();
    status_->setText(QString("%1 BAM(s) ready. Results cleared after source changes.").arg(loaded_bam_paths_.size()));
}

void MainWindow::clear_loaded_bams() {
    if (busy()) return;
    loaded_bam_paths_.clear();
    loaded_index_paths_.clear();
    loaded_engines_.clear();
    evidence_cache_.clear();
    current_bam_path_.clear();
    clear_results();
    refresh_loaded_bams();
    status_->setText("BAM panel cleared.");
}

void MainWindow::refresh_loaded_bams() {
    if (!current_bam_path_.isEmpty() && !loaded_bam_paths_.contains(current_bam_path_)) current_bam_path_.clear();
    bam_labels_ = resource_labels(loaded_bam_paths_);
    refreshing_bam_list_ = true;
    loaded_bams_->clear();
    for (qsizetype i = 0; i < loaded_bam_paths_.size(); ++i) {
        const auto& bam = loaded_bam_paths_[i];
        const bool remote = bam.startsWith("https://");
        const bool current = bam == current_bam_path_;
        auto* item = new QListWidgetItem(QString("%1\n%2 · %3 · Ready")
            .arg(bam_label(bam), current ? "Current" : "Historical", remote ? "HTTPS" : "Local"), loaded_bams_);
        item->setData(Qt::UserRole, bam);
        item->setFlags(item->flags() | Qt::ItemIsUserCheckable);
        item->setCheckState(current ? Qt::Checked : Qt::Unchecked);
        item->setForeground(QColor(current ? (dark_mode_ ? "#c8c1ff" : "#5541c8")
                                           : (dark_mode_ ? "#8fddd2" : "#087568")));
        item->setSizeHint(QSize(0, 48));
        item->setToolTip(QString("%1 sample · check to make this the only current BAM\nBAM: ")
            .arg(current ? "Current" : "Historical") + sanitized_resource_uri(bam) + "\nIndex: "
            + (loaded_index_paths_[i].isEmpty() ? "automatic remote discovery" : loaded_index_paths_[i]));
    }
    refreshing_bam_list_ = false;
    bam_count_->setText(QString("%1 ready").arg(loaded_bam_paths_.size()));
    const bool has_bams = !loaded_bam_paths_.isEmpty();
    run_button_->setEnabled(has_bams && !busy());
    remove_bams_button_->setEnabled(has_bams && !loaded_bams_->selectedItems().isEmpty() && !busy());
    clear_bams_button_->setEnabled(has_bams && !busy());
    schedule_viewer_update();
}

QString MainWindow::bam_label(const QString& path) const {
    const auto found = bam_labels_.constFind(path);
    return found != bam_labels_.cend() ? *found : resource_label(path);
}

void MainWindow::set_current_bam(QListWidgetItem* changed_item) {
    if (refreshing_bam_list_ || changed_item == nullptr || busy()) return;
    const auto path = changed_item->data(Qt::UserRole).toString();
    const auto previous = current_bam_path_;
    if (changed_item->checkState() == Qt::Checked) current_bam_path_ = path;
    else if (current_bam_path_ == path) current_bam_path_.clear();
    if (current_bam_path_ == previous) return;
    refreshing_bam_list_ = true;
    for (int row = 0; row < loaded_bams_->count(); ++row) {
        auto* item = loaded_bams_->item(row);
        const auto item_path = item->data(Qt::UserRole).toString();
        const bool current = item_path == current_bam_path_;
        const bool remote = item_path.startsWith("https://");
        item->setCheckState(current ? Qt::Checked : Qt::Unchecked);
        item->setText(QString("%1\n%2 · %3 · Ready")
            .arg(bam_label(item_path), current ? "Current" : "Historical", remote ? "HTTPS" : "Local"));
    }
    refreshing_bam_list_ = false;
    apply_theme_colors();
    schedule_viewer_update();
    const QString reused = has_results() ? " Existing evidence reused." : "";
    if (has_results()) render_all_results();
    status_->setText(current_bam_path_.isEmpty()
        ? "No current BAM selected; all BAMs are historical." + reused
        : bam_label(current_bam_path_) + " designated as current." + reused);
}

bool MainWindow::has_results() const {
    return !result_variants_.empty() || !last_batch_.results.empty() || !disease_panel_results_.empty()
        || !phase_results_.empty() || !dev_local_phase_results_.empty();
}

void MainWindow::render_all_results() {
    if (!result_variants_.empty() || !last_batch_.results.empty()) render_results();
    render_disease_panel();
    render_phasing();
}

void MainWindow::clear_results() {
    last_batch_ = {};
    result_bam_paths_.clear();
    result_variant_origins_.clear();
    disease_panel_results_.clear();
    disease_panel_result_bam_paths_.clear();
    phase_results_.clear();
    phase_result_bam_paths_.clear();
    dev_local_phase_results_.clear();
    dev_local_phase_result_bam_paths_.clear();
    while (sample_results_layout_ != nullptr && sample_results_layout_->count() > 0) {
        auto* item = sample_results_layout_->takeAt(0);
        delete item->widget();
        delete item;
    }
    result_tables_.clear();
    live_cards_.clear();
    result_skips_.clear();
    result_failures_.clear();
    result_run_bams_.clear();
    result_variants_.clear();
    variant_results_view_ = nullptr;
    sample_results_view_ = nullptr;
    if (sample_results_layout_ != nullptr) {
        sample_results_layout_->addWidget(muted_label("Run the analysis to review results.", sample_results_container_));
    }
    while (disease_panel_layout_ != nullptr && disease_panel_layout_->count() > 0) {
        auto* item = disease_panel_layout_->takeAt(0);
        delete item->widget();
        delete item;
    }
    disease_panel_run_bams_.clear();
    disease_panel_failures_.clear();
    if (disease_panel_layout_ != nullptr) render_disease_panel();
    phase_run_variants_.clear();
    phase_run_bams_.clear();
    render_phasing();
    summary_text_->clear();
    copy_summary_button_->setEnabled(false);
    refresh_outdated_notes();
    schedule_viewer_update();
}

FilterSettings MainWindow::filters() const {
    FilterSettings values;
    values.minimum_mapping_quality = std::max(0, minimum_mapq_->text().toInt());
    values.minimum_base_quality = std::max(0, minimum_baseq_->text().toInt());
    values.include_duplicates = include_duplicates_->isChecked();
    values.include_secondary = include_secondary_->isChecked();
    values.include_supplementary = include_supplementary_->isChecked();
    values.minimum_variant_allele_fraction = 0.0;
    values.minimum_alternate_reads = 1;
    values.minimum_alternate_molecules = 1;
    values.minimum_phasing_support = std::max(1, minimum_phasing_support_->text().toInt());
    values.maximum_phasing_conflict_fraction = std::clamp(
        maximum_phasing_conflict_percent_->text().toDouble() / 100.0, 0.0, 1.0);
    values.molecule_mode = static_cast<MoleculeMode>(molecule_mode_->currentData().toInt());
    values.molecule_tag = molecule_tag_->text().trimmed().toStdString();
    return values;
}

void MainWindow::run_queries() { start_run(RunKind::variants); }

void MainWindow::run_disease_panel() { start_run(RunKind::disease_panel); }

void MainWindow::run_phasing() { start_run(RunKind::phasing); }

void MainWindow::update_clear_variant_buttons() {
    // Off while a run has the boxes locked, and when there is nothing to clear.
    clear_current_button_->setEnabled(current_query_text_->isEnabled() && !current_query_text_->document()->isEmpty());
    clear_historical_button_->setEnabled(historical_query_text_->isEnabled() && !historical_query_text_->document()->isEmpty());
}

void MainWindow::set_run_controls_enabled(const bool enabled) {
    run_button_->setEnabled(enabled);
    disease_panel_run_button_->setEnabled(enabled);
    update_phasing_selection();  // Enables Try phasing only when idle with two variants checked.
    if (!enabled) phasing_run_button_->setEnabled(false);  // The run has not started yet, so busy() is still false.
    load_bams_button_->setEnabled(enabled);
    loaded_bams_->setEnabled(enabled);
    current_query_text_->setEnabled(enabled);
    historical_query_text_->setEnabled(enabled);
    update_clear_variant_buttons();
    if (!enabled) {
        remove_bams_button_->setEnabled(false);
        clear_bams_button_->setEnabled(false);
    }
}

void MainWindow::stop_run() {
    if (!live_run_ || !watcher_.isRunning() || live_run_->cancelled.exchange(true)) return;
    // Queued jobs are dropped and dev-local phasing aborts at its next check;
    // lookups already reading a BAM finish first, so this takes a moment.
    for (auto* button : {stop_button_, disease_panel_stop_button_, phasing_stop_button_}) {
        button->setEnabled(false);
        button->setText("Stopping…");
    }
    (run_kind_ == RunKind::disease_panel ? disease_panel_status_ : run_kind_ == RunKind::phasing ? phasing_status_ : status_)
        ->setText("Stopping, keeping finished results…");
}

void MainWindow::start_run(const RunKind kind) {
    if (busy()) return;
    const bool panel_run = kind == RunKind::disease_panel;
    const bool phasing_run = kind == RunKind::phasing;
    if (loaded_engines_.empty()) {
        QMessageBox::warning(this, "No prepared BAMs", "Add at least one BAM to the BAM panel first.");
        return;
    }
    if (!minimum_mapq_->hasAcceptableInput() || !minimum_baseq_->hasAcceptableInput()
        || !minimum_phasing_support_->hasAcceptableInput() || !maximum_phasing_conflict_percent_->hasAcceptableInput()) {
        QMessageBox::warning(this, "Invalid evidence filters",
            "MapQ and baseQ must be integers from 0 to 255, phase support must be at least 1, and maximum conflict must be from 0% to 100%.");
        return;
    }
    const auto selected_tag_mode = molecule_mode_->currentData().toInt() == static_cast<int>(MoleculeMode::selected_tag);
    const auto molecule_tag = molecule_tag_->text().trimmed();
    if (selected_tag_mode && (molecule_tag.size() != 2 || !molecule_tag.front().isLetter()
        || !molecule_tag.back().isLetterOrNumber())) {
        QMessageBox::warning(this, "Invalid molecule tag",
            "A specific BAM molecule tag must contain exactly two characters: a letter followed by a letter or number.");
        tabs_->setCurrentIndex(settings_tab_index_);
        molecule_tag_->setFocus();
        return;
    }
    save_analysis_settings();
    // A disease-panel run looks up only the panel hotspots, a variant run only
    // the entered variants, and a phasing run only the pairs checked for it.
    const bool variant_run = kind == RunKind::variants;
    auto current_parsed = variant_run ? parse_queries(current_query_text_->toPlainText().toStdString()) : ParsedQueries{};
    auto historical_parsed = variant_run ? parse_queries(historical_query_text_->toPlainText().toStdString()) : ParsedQueries{};
    std::vector<VariantQuery> current_variants;
    std::vector<VariantQuery> historical_variants;
    std::vector<std::string> errors;
    const auto collect = [&errors](ParsedQueries& parsed, std::vector<VariantQuery>& destination, const std::string& label) {
        for (auto& error : parsed.errors) errors.push_back('[' + label + "] " + std::move(error));
        for (auto& query : parsed.queries) {
            if (auto* variant = std::get_if<VariantQuery>(&query)) destination.push_back(std::move(*variant));
            else errors.push_back('[' + label + "] " + std::get<RegionQuery>(query).source_text
                + ": enter a specific REF>ALT variant rather than a region");
        }
    };
    collect(current_parsed, current_variants, "Current variants");
    collect(historical_parsed, historical_variants, "Historical variants");
    auto classified = classify_variants(current_variants, historical_variants);
    if (variant_run && classified.empty()) {
        QStringList problems;
        for (const auto& error : errors) {
            if (problems.size() == 5) break;
            problems << QString::fromStdString(error);
        }
        QMessageBox::information(this, "No variants to calculate",
            "Enter at least one REF>ALT variant under Current or Historical variants. "
            "Disease-panel hotspots run separately from the Disease panel tab."
            + (problems.isEmpty() ? QString() : "\n\n" + problems.join('\n')));
        return;
    }
    const auto panel_variants = panel_run ? unique_disease_panel_variants() : std::vector<VariantQuery>{};
    // Phasing runs only from the Phasing tab: every pair of the checked variants.
    std::vector<VariantQuery> phase_variants;
    std::vector<std::pair<VariantQuery, VariantQuery>> phasing_pairs;
    std::vector<std::vector<VariantQuery>> dev_local_phasing_groups;
    if (phasing_run) {
        phase_variants = checked_phasing_variants();
        if (phase_variants.size() < 2) {
            QMessageBox::information(this, "Check two variants", "Check at least two variants to phase.");
            return;
        }
        constexpr std::size_t maximum_phasing_pairs = 10000;
        for (std::size_t first = 0; first < phase_variants.size() && phasing_pairs.size() < maximum_phasing_pairs; ++first) {
            for (std::size_t second = first + 1; second < phase_variants.size(); ++second) {
                if (phasing_pairs.size() == maximum_phasing_pairs) {
                    errors.push_back("[Phasing] Pairwise phasing is limited to 10,000 variant pairs per run.");
                    break;
                }
                phasing_pairs.emplace_back(phase_variants[first], phase_variants[second]);
            }
        }
        if (phasing_include_local_->isChecked()) {
            // Local phasing walks markers along one contig, so it gets one group per contig.
            std::map<std::string, std::vector<VariantQuery>> by_contig;
            for (const auto& query : phase_variants) by_contig[normalized_gene(query.contig)].push_back(query);
            for (auto& [contig, variants] : by_contig) {
                (void)contig;
                if (variants.size() >= 2) dev_local_phasing_groups.push_back(std::move(variants));
            }
        }
    }
    const auto filter_values = filters();
    run_filters_ = filter_values;
    const auto bams = loaded_bam_paths_;
    const auto engines = loaded_engines_;
    auto cache_snapshot = evidence_cache_;
    set_run_controls_enabled(false);
    run_kind_ = kind;
    if (panel_run) {
        disease_panel_status_->setText(QString("Checking %1 disease-panel hotspot(s) across %2 prepared BAM(s)…")
            .arg(panel_variants.size()).arg(bams.size()));
    } else if (phasing_run) {
        phasing_status_->setText(QString("Phasing %1 variant pair(s)%2 across %3 prepared BAM(s)…")
            .arg(phasing_pairs.size())
            .arg(dev_local_phasing_groups.empty() ? QString()
                : QString(" and %1 local phasing group(s)").arg(dev_local_phasing_groups.size()))
            .arg(bams.size()));
    } else {
        status_->setText(QString("Calculating %1 entered variant(s) across %2 prepared BAM(s)…")
            .arg(classified.size()).arg(bams.size()));
    }
    // For current-only variants the current BAM is checked first, and the
    // historical BAMs are looked up only if it has enough ALT molecules.
    std::optional<int> skip_minimum;
    std::optional<std::size_t> current_source;
    if (skip_historical_->isChecked() && skip_historical_molecules_->hasAcceptableInput() && !current_bam_path_.isEmpty()) {
        const auto index = bams.indexOf(current_bam_path_);
        if (index >= 0) {
            skip_minimum = skip_historical_molecules_->text().toInt();
            current_source = static_cast<std::size_t>(index);
        }
    }
    live_run_ = std::make_shared<LiveRun>();
    if (panel_run) start_live_disease_panel(bams);
    else if (phasing_run) start_live_phasing();
    else start_live_results(classified, bams);
    watcher_.setFuture(QtConcurrent::run([classified = std::move(classified), errors = std::move(errors),
                                          panel_variants, phase_variants = std::move(phase_variants),
                                          phasing_pairs = std::move(phasing_pairs),
                                          dev_local_phasing_groups = std::move(dev_local_phasing_groups),
                                          filter_values, bams, engines,
                                          cache_snapshot = std::move(cache_snapshot),
                                          skip_minimum, current_source, live = live_run_,
                                          current_label = bam_label(current_bam_path_)] {
        MultiBamBatch combined;
        combined.batch.errors = errors;
        combined.bams = bams;
        combined.phase_variants = phase_variants;
        combined.variants = classified;
        // Each (BAM, variant) evaluation, phase pair and dev-local gene group is
        // an independent job. Jobs run in parallel and write only to their own
        // slot; results are then assembled in the original order, so the output
        // does not depend on scheduling. Engines are safe to share: each keeps a
        // small pool of reader handles so one BAM can serve several jobs at once.
        // Every finished evaluation is also posted to `live` for the UI.
        struct EvidenceJob {
            std::size_t source_index{};
            VariantQuery query;
            std::string key;
            QString variant_key;
            bool disease_panel = false;
            std::optional<std::size_t> gate;      // Current-BAM job that decides whether this one runs.
            std::vector<std::size_t> dependents;  // Historical jobs waiting on this one.
            std::optional<VariantEvidence> result;
            std::vector<std::string> errors;
            QString skipped;
            bool stopped = false;  // Not run because the user stopped the calculation.
            bool reported = false;
        };
        const auto source_count = engines.size();
        std::vector<std::string> bam_keys;
        bam_keys.reserve(source_count);
        for (std::size_t index = 0; index < source_count; ++index) bam_keys.push_back(bams[static_cast<qsizetype>(index)].toStdString());
        const auto cached_evidence = [&](const std::size_t source_index, const std::string& key) -> const VariantEvidence* {
            const auto cached_bam = cache_snapshot.find(bam_keys[source_index]);
            if (cached_bam == cache_snapshot.end()) return nullptr;
            const auto cached = cached_bam->second.find(key);
            return cached == cached_bam->second.end() ? nullptr : &cached->second;
        };
        const auto post = [&live](LiveUpdate update) {
            std::lock_guard lock(live->mutex);
            live->updates.push_back(std::move(update));
        };
        const auto stopped = [&live] { return live->cancelled.load(); };
        const QString stopped_note = "calculation was stopped before this BAM was looked up";
        std::vector<QString> panel_build_errors(source_count);
        if (!panel_variants.empty()) {
            for (std::size_t source_index = 0; source_index < source_count; ++source_index) {
                if (const auto error = disease_panel_build_error(engines[source_index]->sequences())) {
                    panel_build_errors[source_index] = QString::fromStdString(*error);
                }
            }
        }
        // Names the BAM: another one may be designated as current after the run.
        const auto skip_reason = [&](const VariantEvidence& current) -> QString {
            if (!skip_minimum || current.counts.alternate_molecules >= *skip_minimum || current.counts.alternate_reads_outside_vaf > 0) return {};
            if (current.counts.depth() == 0) {
                return QString("Skipped: no usable reads cover this position in %1, the current BAM of this run (fewer than %2 ALT "
                               "molecules; see Settings)").arg(current_label, QString::number(*skip_minimum));
            }
            // Reads first, as everywhere else; molecules only beside ALT reads.
            const auto& counts = current.counts;
            auto have = QString("%1/%2 ALT reads").arg(counts.alternate_reads).arg(counts.informative_read_depth());
            if (counts.alternate_reads > 0 || counts.alternate_molecules > 0) {
                have += QString(" and %1 ALT molecule%2").arg(counts.alternate_molecules)
                    .arg(counts.alternate_molecules == 1 ? "" : "s");
            }
            return QString("Skipped: %1, the current BAM of this run, has %2; historical BAMs are looked up at %3 or more "
                           "ALT molecules (see Settings)").arg(current_label, have, QString::number(*skip_minimum));
        };

        std::vector<EvidenceJob> evidence_jobs;
        std::vector<std::unordered_map<std::string, std::size_t>> job_by_key(source_count);
        std::vector<std::unordered_map<std::string, QString>> skipped_upfront(source_count);
        const auto add_job = [&](const std::size_t source_index, const VariantQuery& query, const std::string& key,
                                 const bool disease_panel) {
            job_by_key[source_index].emplace(key, evidence_jobs.size());
            EvidenceJob job;
            job.source_index = source_index;
            job.query = query;
            job.key = key;
            job.variant_key = VisualizationPanel::variant_key(query);
            job.disease_panel = disease_panel;
            evidence_jobs.push_back(std::move(job));
            return evidence_jobs.size() - 1;
        };
        for (const auto& item : classified) {
            const auto key = evidence_cache_key(item.query, filter_values);
            const auto variant_key = VisualizationPanel::variant_key(item.query);
            const bool gated = skip_minimum && current_source && item.origin == VariantOrigin::current;
            std::optional<std::size_t> current_job;
            const VariantEvidence* current_cached = nullptr;
            if (gated) {
                current_cached = cached_evidence(*current_source, key);
                if (current_cached == nullptr) current_job = add_job(*current_source, item.query, key, false);
            }
            for (std::size_t source_index = 0; source_index < source_count; ++source_index) {
                if (const auto* cached = cached_evidence(source_index, key)) {
                    post({source_index, variant_key, *cached, {}, false});
                    continue;
                }
                if (job_by_key[source_index].contains(key)) continue;
                if (gated && current_cached != nullptr) {
                    if (auto reason = skip_reason(*current_cached); !reason.isEmpty()) {
                        skipped_upfront[source_index].emplace(key, reason);
                        post({source_index, variant_key, std::nullopt, reason, false});
                        continue;
                    }
                }
                const auto job = add_job(source_index, item.query, key, false);
                if (current_job) {
                    evidence_jobs[job].gate = current_job;
                    evidence_jobs[*current_job].dependents.push_back(job);
                }
            }
        }
        for (const auto& query : panel_variants) {
            const auto key = evidence_cache_key(query, filter_values);
            for (std::size_t source_index = 0; source_index < source_count; ++source_index) {
                if (!panel_build_errors[source_index].isEmpty()) {
                    post({source_index, VisualizationPanel::variant_key(query), std::nullopt, {}, true,
                          panel_build_errors[source_index]});
                    continue;
                }
                if (cached_evidence(source_index, key) != nullptr) continue;
                if (const auto found = job_by_key[source_index].find(key); found != job_by_key[source_index].end()) {
                    auto& job = evidence_jobs[found->second];
                    if (job.gate) {
                        auto& dependents = evidence_jobs[*job.gate].dependents;
                        dependents.erase(std::remove(dependents.begin(), dependents.end(), found->second), dependents.end());
                        job.gate.reset();
                    }
                    continue;
                }
                skipped_upfront[source_index].erase(key);
                add_job(source_index, query, key, true);
            }
        }

        struct PhaseSlot {
            PhaseEvidence result;
            std::optional<std::string> error;
            bool stopped = false;
        };
        struct DevLocalSlot {
            std::vector<DevLocalPhaseEvidence> results;
            std::optional<std::string> error;
            bool stopped = false;
        };
        std::vector<PhaseSlot> phase_slots(source_count * phasing_pairs.size());
        std::vector<DevLocalSlot> dev_local_slots(source_count * dev_local_phasing_groups.size());
        live->total = static_cast<int>(evidence_jobs.size() + phase_slots.size() + dev_local_slots.size());
        live->phasing_total = static_cast<int>(phase_slots.size() + dev_local_slots.size());

        // Declared before the pool so they outlive its threads.
        std::mutex done_mutex;
        std::condition_variable done;
        std::size_t outstanding = 0;
        const auto finish = [&] {
            ++live->completed;
            std::lock_guard lock(done_mutex);
            if (--outstanding == 0) done.notify_all();
        };
        QThreadPool pool;
        pool.setMaxThreadCount(std::max(1, QThread::idealThreadCount()));
        const auto start = [&](std::function<void()> work) {
            {
                std::lock_guard lock(done_mutex);
                ++outstanding;
            }
            pool.start([work = std::move(work), &finish] {
                work();
                finish();
            });
        };
        std::function<void(std::size_t)> run_evidence = [&](const std::size_t index) {
            auto& job = evidence_jobs[index];
            const auto& bam = bams[static_cast<qsizetype>(job.source_index)];
            if (stopped()) {
                // Neither this lookup nor the historical ones waiting on it run.
                const auto mark_stopped = [&](EvidenceJob& not_run) {
                    not_run.stopped = true;
                    LiveUpdate update{not_run.source_index, not_run.variant_key, std::nullopt, {}, false};
                    update.stopped = true;
                    post(std::move(update));
                };
                mark_stopped(job);
                for (const auto dependent : job.dependents) {
                    mark_stopped(evidence_jobs[dependent]);
                    ++live->completed;
                }
                return;
            }
            try {
                auto evaluated = engines[job.source_index]->evaluate({Query{job.query}}, filter_values);
                job.errors = std::move(evaluated.errors);
                if (!evaluated.results.empty()) {
                    if (auto* result = std::get_if<VariantEvidence>(&evaluated.results.front())) {
                        result->reads.clear();
                        result->reads.shrink_to_fit();
                        job.result = std::move(*result);
                    }
                }
            } catch (const std::exception& error) {
                job.errors.push_back(sanitized_error(error.what(), bam));
            }
            QString failure;
            if (!job.result) {
                QStringList messages;
                for (const auto& error : job.errors) messages << QString::fromStdString(error);
                failure = messages.isEmpty() ? QString("No result") : messages.join("; ");
            }
            post({job.source_index, job.variant_key, job.result, {}, !job.result, failure});
            // Release or skip the historical lookups that waited on this result.
            const auto reason = job.result ? skip_reason(*job.result) : QString();
            for (const auto dependent : job.dependents) {
                if (reason.isEmpty()) {
                    start([&run_evidence, dependent] { run_evidence(dependent); });
                    continue;
                }
                auto& skipped = evidence_jobs[dependent];
                skipped.skipped = reason;
                ++live->skipped;
                ++live->completed;
                post({skipped.source_index, skipped.variant_key, std::nullopt, reason, false});
            }
        };
        // Gating jobs first, so the historical lookups they release start early.
        for (std::size_t index = 0; index < evidence_jobs.size(); ++index) {
            if (!evidence_jobs[index].dependents.empty()) start([&run_evidence, index] { run_evidence(index); });
        }
        for (std::size_t index = 0; index < evidence_jobs.size(); ++index) {
            const auto& job = evidence_jobs[index];
            if (job.dependents.empty() && !job.gate) start([&run_evidence, index] { run_evidence(index); });
        }
        for (std::size_t pair = 0; pair < phasing_pairs.size(); ++pair) {
            for (std::size_t source_index = 0; source_index < source_count; ++source_index) {
                start([&, pair, source_index] {
                    auto& slot = phase_slots[source_index * phasing_pairs.size() + pair];
                    const auto& [first, second] = phasing_pairs[pair];
                    if (stopped()) {
                        slot.stopped = true;
                        ++live->phasing_completed;
                        return;
                    }
                    try {
                        slot.result = engines[source_index]->phase_pair(first, second, filter_values);
                    } catch (const std::exception& error) {
                        slot.error = sanitized_error(error.what(), bams[static_cast<qsizetype>(source_index)]);
                        slot.result.first = first;
                        slot.result.second = second;
                        slot.result.gene = first.gene.empty() ? second.gene : first.gene;
                        slot.result.classification = PhaseClassification::indeterminate;
                        slot.result.reason = *slot.error;
                    }
                    ++live->phasing_completed;
                });
            }
        }
        for (std::size_t group = 0; group < dev_local_phasing_groups.size(); ++group) {
            for (std::size_t source_index = 0; source_index < source_count; ++source_index) {
                start([&, group, source_index] {
                    auto& slot = dev_local_slots[source_index * dev_local_phasing_groups.size() + group];
                    try {
                        if (stopped()) throw CalculationCancelled();
                        slot.results = engines[source_index]->dev_local_phase(dev_local_phasing_groups[group], filter_values,
                                                                              &live->cancelled);
                    } catch (const CalculationCancelled&) {
                        slot.stopped = true;
                        slot.results.clear();
                    } catch (const std::exception& error) {
                        slot.error = sanitized_error(error.what(), bams[static_cast<qsizetype>(source_index)]);
                    }
                    ++live->phasing_completed;
                });
            }
        }
        {
            std::unique_lock lock(done_mutex);
            done.wait(lock, [&] { return outstanding == 0; });
        }
        pool.waitForDone();

        combined.stopped = stopped();
        const auto labels = resource_labels(bams);
        const auto stopped_jobs = static_cast<std::size_t>(std::count_if(evidence_jobs.begin(), evidence_jobs.end(),
            [](const EvidenceJob& job) { return job.stopped; }));
        const auto stopped_phase = static_cast<std::size_t>(std::count_if(phase_slots.begin(), phase_slots.end(),
            [](const PhaseSlot& slot) { return slot.stopped; }));
        const auto stopped_dev_local = static_cast<std::size_t>(std::count_if(dev_local_slots.begin(), dev_local_slots.end(),
            [](const DevLocalSlot& slot) { return slot.stopped; }));
        combined.stopped_calculations = stopped_jobs + stopped_phase + stopped_dev_local;
        combined.skipped = static_cast<std::size_t>(live->skipped.load());
        for (const auto& entries : skipped_upfront) combined.skipped += entries.size();
        combined.calculations = evidence_jobs.size() - static_cast<std::size_t>(live->skipped.load()) - stopped_jobs;
        combined.phase_calculations = phase_slots.size() - stopped_phase;
        combined.dev_local_phase_calculations = dev_local_slots.size() - stopped_dev_local;
        for (std::size_t source_index = 0; source_index < source_count; ++source_index) {
            const auto& bam = bams[static_cast<qsizetype>(source_index)];
            const auto& bam_key = bam_keys[source_index];
            const auto bam_label = "[" + labels.value(bam).toStdString() + "] ";
            // Returns the evidence for a variant in this BAM, reporting a job's
            // errors the first time its result is used.
            const auto evidence_for = [&](const VariantQuery& query, const bool from_panel) -> std::optional<VariantEvidence> {
                const auto key = evidence_cache_key(query, filter_values);
                if (const auto* cached = cached_evidence(source_index, key)) {
                    ++combined.cache_hits;
                    return *cached;
                }
                if (const auto skipped = skipped_upfront[source_index].find(key); skipped != skipped_upfront[source_index].end()) {
                    combined.skips.insert(VisualizationPanel::variant_key(query) + '\t' + bam, skipped->second);
                    return std::nullopt;
                }
                auto& job = evidence_jobs[job_by_key[source_index].at(key)];
                if (!job.skipped.isEmpty()) {
                    combined.skips.insert(job.variant_key + '\t' + bam, job.skipped);
                    return std::nullopt;
                }
                if (job.stopped) {
                    // Panel rows show failures; entered-variant rows show skips.
                    if (from_panel) combined.failures.insert(job.variant_key + '\t' + bam, stopped_note);
                    else combined.skips.insert(job.variant_key + '\t' + bam, "Stopped: " + stopped_note);
                    return std::nullopt;
                }
                if (!job.result) {
                    QStringList messages;
                    for (const auto& error : job.errors) messages << QString::fromStdString(error);
                    combined.failures.insert(job.variant_key + '\t' + bam, messages.join("; "));
                }
                if (from_panel && !job.disease_panel && job.result) ++combined.cache_hits;
                if (!job.reported) {
                    job.reported = true;
                    for (const auto& error : job.errors) {
                        combined.batch.errors.push_back(bam_label + (job.disease_panel ? "[Disease panel] " : "") + error);
                    }
                    if (job.result) combined.cache_updates[bam_key][key] = *job.result;
                }
                return job.result;
            };
            for (const auto& item : classified) {
                auto evidence = evidence_for(item.query, false);
                if (!evidence) continue;
                evidence->query = item.query;
                combined.batch.results.emplace_back(std::move(*evidence));
                combined.result_bams.append(bam);
                combined.result_variant_origins.push_back(item.origin);
            }
            const auto& build_error = panel_build_errors[source_index];
            if (build_error.isEmpty()) {
                for (const auto& query : panel_variants) {
                    auto evidence = evidence_for(query, true);
                    if (!evidence) continue;
                    evidence->query = query;
                    combined.disease_panel_results.push_back(std::move(*evidence));
                    combined.disease_panel_result_bams.append(bam);
                }
            } else {
                combined.batch.errors.push_back(bam_label + "[Disease panel] " + build_error.toStdString());
                for (const auto& query : panel_variants) {
                    combined.failures.insert(VisualizationPanel::variant_key(query) + '\t' + bam, build_error);
                }
            }
            for (std::size_t pair = 0; pair < phasing_pairs.size(); ++pair) {
                auto& slot = phase_slots[source_index * phasing_pairs.size() + pair];
                if (slot.stopped) continue;
                if (slot.error) combined.batch.errors.push_back(bam_label + "[Phasing] " + *slot.error);
                combined.phase_results.push_back(std::move(slot.result));
                combined.phase_result_bams.append(bam);
            }
            for (std::size_t group = 0; group < dev_local_phasing_groups.size(); ++group) {
                auto& slot = dev_local_slots[source_index * dev_local_phasing_groups.size() + group];
                if (slot.stopped) continue;
                if (slot.error) {
                    const auto& variants = dev_local_phasing_groups[group];
                    for (std::size_t first = 0; first < variants.size(); ++first) {
                        for (std::size_t second = first + 1; second < variants.size(); ++second) {
                            if (same_genomic_allele(variants[first], variants[second])) continue;
                            DevLocalPhaseEvidence failed;
                            failed.first = variants[first];
                            failed.second = variants[second];
                            failed.gene = variants[first].gene.empty() ? variants[second].gene : variants[first].gene;
                            failed.reason = *slot.error;
                            combined.dev_local_phase_results.push_back(std::move(failed));
                            combined.dev_local_phase_result_bams.append(bam);
                        }
                    }
                    combined.batch.errors.push_back(bam_label + "[Dev local phasing] " + *slot.error);
                    continue;
                }
                for (auto& result : slot.results) {
                    combined.dev_local_phase_results.push_back(std::move(result));
                    combined.dev_local_phase_result_bams.append(bam);
                }
            }
        }
        return combined;
    }));
    refresh_outdated_notes();  // The results being replaced need no note any more.
}

void MainWindow::show_results() {
    auto combined = watcher_.result();
    live_timer_->stop();
    live_run_.reset();
    live_cards_.clear();
    progress_->setVisible(false);
    disease_panel_progress_->setVisible(false);
    phasing_progress_->setVisible(false);
    stop_button_->setVisible(false);
    disease_panel_stop_button_->setVisible(false);
    phasing_stop_button_->setVisible(false);
    const auto stopped_text = combined.stopped
        ? QString(" · stopped early, %1 calculation(s) not run").arg(combined.stopped_calculations) : QString();
    for (auto& [bam, entries] : combined.cache_updates) {
        auto& destination = evidence_cache_[bam];
        for (auto& [key, evidence] : entries) destination[key] = std::move(evidence);
    }
    set_run_controls_enabled(true);
    refresh_loaded_bams();
    if (run_kind_ == RunKind::phasing) {
        // Only the phasing results change; VAF and panel results stay.
        phase_results_ = std::move(combined.phase_results);
        phase_result_bam_paths_ = std::move(combined.phase_result_bams);
        dev_local_phase_results_ = std::move(combined.dev_local_phase_results);
        dev_local_phase_result_bam_paths_ = std::move(combined.dev_local_phase_result_bams);
        phase_run_variants_ = std::move(combined.phase_variants);
        phase_run_bams_ = combined.bams;
        phase_filters_ = run_filters_;
        render_phasing();
        int cis = 0;
        int trans = 0;
        for (const auto& phase : phase_results_) {
            cis += phase.classification == PhaseClassification::cis ? 1 : 0;
            trans += phase.classification == PhaseClassification::trans ? 1 : 0;
        }
        phasing_status_->setText(QString("%1 pair result(s) ready · %2 cis · %3 trans · %4 not resolved or not phaseable · %5 issue(s)")
            .arg(phase_results_.size()).arg(cis).arg(trans).arg(phase_results_.size() - static_cast<std::size_t>(cis + trans))
            .arg(combined.batch.errors.size()) + stopped_text);
        phasing_status_->setToolTip(combined.batch.errors.empty() ? QString() : [&] {
            QStringList lines;
            for (const auto& error : combined.batch.errors) lines << QString::fromStdString(error);
            return lines.join('\n');
        }());
    } else if (run_kind_ == RunKind::disease_panel) {
        // Only the panel results change; the entered-variant results stay.
        disease_panel_results_ = std::move(combined.disease_panel_results);
        disease_panel_result_bam_paths_ = std::move(combined.disease_panel_result_bams);
        disease_panel_run_bams_ = combined.bams;
        disease_panel_failures_ = combined.failures;
        disease_panel_filters_ = run_filters_;
        render_disease_panel();
        update_viewer_state();
        int present = 0;
        for (const auto& evidence : disease_panel_results_) present += evidence_present(evidence) ? 1 : 0;
        disease_panel_status_->setText(QString("%1 hotspot result(s) ready · %2 with evidence present · %3 reused · %4 calculated · %5 issue(s)")
            .arg(disease_panel_results_.size()).arg(present).arg(combined.cache_hits).arg(combined.calculations)
            .arg(combined.batch.errors.size()) + stopped_text);
        disease_panel_status_->setToolTip(combined.batch.errors.empty() ? QString() : [&] {
            QStringList lines;
            for (const auto& error : combined.batch.errors) lines << QString::fromStdString(error);
            return lines.join('\n');
        }());
    } else {
        result_run_bams_ = combined.bams;
        result_variants_ = std::move(combined.variants);
        // Failed or stopped lookups still belong to the submitted variant set.
        QSet<QString> entered_keys;
        for (const auto& item : result_variants_) entered_keys.insert(VisualizationPanel::variant_key(item.query));
        no_call_keys_.intersect(entered_keys);
        result_skips_ = combined.skips;
        result_failures_ = combined.failures;
        last_batch_ = std::move(combined.batch);
        result_bam_paths_ = std::move(combined.result_bams);
        result_variant_origins_ = std::move(combined.result_variant_origins);
        result_filters_ = run_filters_;
        render_results();
        update_viewer_state();
        status_->setText(QString("%1 VAF result(s) ready · %2 reused · %3 calculated · %4 issue(s)")
            .arg(last_batch_.results.size()).arg(combined.cache_hits).arg(combined.calculations)
            .arg(last_batch_.errors.size())
            + (combined.skipped > 0 ? QString(" · %1 historical lookup(s) skipped").arg(combined.skipped) : QString())
            + stopped_text);
    }
    refresh_outdated_notes();
    if (!queued_receiver_bams_.isEmpty()) {
        QTimer::singleShot(0, this, [this] { load_queued_receiver_bams(); });
    }
}

void MainWindow::render_disease_panel(const bool live) {
    while (disease_panel_layout_->count() > 0) {
        auto* item = disease_panel_layout_->takeAt(0);
        delete item->widget();
        delete item;
    }
    const auto bams = display_bam_order(live ? live_run_bams_ : disease_panel_run_bams_);
    if (!live && (bams.isEmpty() || disease_panel_run_bams_.isEmpty())) {
        disease_panel_layout_->addWidget(muted_label(loaded_bam_paths_.isEmpty()
            ? QString("Add at least one BAM, then click Run disease panel.")
            : QString("Click Run disease panel to check the hotspots in the %1 prepared BAM(s).").arg(loaded_bam_paths_.size()),
            disease_panel_container_));
        return;
    }

    const auto& groups = disease_panel_groups();
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
        const auto& group = groups[group_index];
        const auto set_hint = "panel:" + QString::number(group_index);
        auto* section = new QWidget(disease_panel_container_);
        auto* layout = new QVBoxLayout(section);
        layout->setContentsMargins(0, 6, 0, 0);
        layout->setSpacing(8);
        layout->addWidget(section_title(QString::fromStdString(group.disease), section));
        if (!group.note.empty()) layout->addWidget(muted_label(QString::fromStdString(group.note), section));
        for (const auto& query : group.variants) {
            auto card = variant_card_data(query, VariantOrigin::current, bams, set_hint);
            card.badge = "Panel hotspot";  // Not entered as current or historical.
            const auto key = VisualizationPanel::variant_key(query);
            for (qsizetype row = 0; row < bams.size(); ++row) {
                auto& sample = card.samples[static_cast<std::size_t>(row)];
                if (live) continue;  // Rows start waiting.
                const VariantEvidence* evidence = nullptr;
                for (std::size_t index = 0; index < disease_panel_results_.size(); ++index) {
                    if (disease_panel_result_bam_paths_[static_cast<qsizetype>(index)] == bams[row]
                        && same_genomic_allele(disease_panel_results_[index].query, query)) {
                        evidence = &disease_panel_results_[index];
                        break;
                    }
                }
                if (evidence != nullptr) {
                    fill_card_sample(sample, *evidence);
                    continue;
                }
                sample.state = SampleState::not_evaluated;
                if (const auto failure = disease_panel_failures_.find(key + '\t' + bams[row]); failure != disease_panel_failures_.end()) {
                    sample.note = "No result: " + *failure;
                }
            }
            auto* widget = new VariantCard(card, dark_mode_, section);
            layout->addWidget(widget);
            if (live) live_cards_[key].append(widget);
        }
        disease_panel_layout_->addWidget(section);
    }
}

void MainWindow::render_external_resources() {
    VariantQuery previously_selected;
    bool had_selection = false;
    const auto previous_index = external_variant_selector_->currentIndex();
    if (previous_index >= 0 && static_cast<std::size_t>(previous_index) < external_variants_.size()) {
        previously_selected = external_variants_[static_cast<std::size_t>(previous_index)];
        had_selection = true;
    }

    const auto input = without_no_calls(classified_input(current_query_text_, historical_query_text_), no_call_keys_);
    const auto& classified = input.variants;
    const auto issue_count = input.issues;
    external_variants_.clear();
    external_variants_.reserve(classified.size());
    for (const auto& item : classified) external_variants_.push_back(item.query);

    const QSignalBlocker blocker(external_variant_selector_);
    external_variant_selector_->clear();
    int selected_index = -1;
    for (std::size_t index = 0; index < classified.size(); ++index) {
        const auto label = display_query(classified[index].query) + "  ·  "
            + variant_origin_label(classified[index].origin);
        external_variant_selector_->addItem(label);
        if (had_selection && same_genomic_allele(previously_selected, classified[index].query)) {
            selected_index = static_cast<int>(index);
        }
    }
    if (!external_variants_.empty()) external_variant_selector_->setCurrentIndex(std::max(0, selected_index));
    external_variant_selector_->setEnabled(!external_variants_.empty());
    external_parse_status_->setText(issue_count == 0
        ? QString("%1 structured variant(s) available from the VAF workspace.").arg(external_variants_.size())
        : QString("%1 structured variant(s) available; %2 invalid or region input(s) are not linkable.")
            .arg(external_variants_.size()).arg(issue_count));
    refresh_external_resource_rows();
}

void MainWindow::refresh_external_resource_rows() {
    external_resource_table_->setRowCount(0);
    external_open_button_->setEnabled(false);
    const auto index = external_variant_selector_->currentIndex();
    if (index < 0 || static_cast<std::size_t>(index) >= external_variants_.size()) {
        external_variant_identifier_->setText("Enter a specific genomic REF>ALT variant in the VAF workspace.");
        external_copy_button_->setEnabled(false);
        return;
    }
    const auto& query = external_variants_[static_cast<std::size_t>(index)];
    external_variant_identifier_->setText("Structured identifier: "
        + QString::fromStdString(external_variant_identifier(query)) + " · GRCh37 / hg19");
    external_copy_button_->setEnabled(true);
    const auto links = external_resource_links(query);
    int first_enabled = -1;
    for (std::size_t link_index = 0; link_index < links.size(); ++link_index) {
        const auto& link = links[link_index];
        const auto row = external_resource_table_->rowCount();
        external_resource_table_->insertRow(row);
        const QList<QString> values{
            QString::fromStdString(link.provider),
            link.enabled ? QString::fromStdString(link.identifier) : "Not sent",
            QString::fromStdString(link.note),
            link.enabled ? "Available" : QString::fromStdString(link.disabled_reason),
        };
        for (int column = 0; column < values.size(); ++column) {
            auto* item = new QTableWidgetItem(values[column]);
            item->setTextAlignment(column == 0 || column == 2 ? Qt::AlignVCenter | Qt::AlignLeft
                                                               : Qt::AlignCenter);
            if (!link.enabled) {
                item->setFlags(item->flags() & ~Qt::ItemIsEnabled & ~Qt::ItemIsSelectable);
                item->setToolTip(QString::fromStdString(link.disabled_reason));
            }
            external_resource_table_->setItem(row, column, item);
        }
        if (link.enabled && first_enabled < 0) first_enabled = static_cast<int>(link_index);
    }
    if (first_enabled >= 0) external_resource_table_->selectRow(first_enabled);
}

void MainWindow::select_external_variant(const VariantQuery& query) {
    const auto find = [&] {
        return std::find_if(external_variants_.begin(), external_variants_.end(),
                            [&](const VariantQuery& entry) { return same_genomic_allele(entry, query); });
    };
    if (find() == external_variants_.end()) render_external_resources();
    if (find() == external_variants_.end()) {
        // A hotspot, or a variant since edited out of the workspace or marked NOCALL.
        external_variants_.push_back(query);
        external_variant_selector_->addItem(display_query(query) + "  ·  Not in the VAF workspace");
        external_variant_selector_->setEnabled(true);
    }
    external_variant_selector_->setCurrentIndex(static_cast<int>(find() - external_variants_.begin()));
    tabs_->setCurrentIndex(external_tab_index_);
}

std::vector<VariantQuery> MainWindow::checked_phasing_variants() const {
    std::vector<VariantQuery> chosen;
    for (const auto& choice : phasing_choices_) {
        if (!choice.box->isChecked()) continue;
        const bool duplicate = std::any_of(chosen.begin(), chosen.end(), [&](const VariantQuery& existing) {
            return same_genomic_allele(existing, choice.query);
        });
        if (!duplicate) chosen.push_back(choice.query);
    }
    std::sort(chosen.begin(), chosen.end(), [](const VariantQuery& left, const VariantQuery& right) {
        return std::tie(left.contig, left.position, left.reference, left.alternate)
            < std::tie(right.contig, right.position, right.reference, right.alternate);
    });
    return chosen;
}

void MainWindow::refresh_phasing_variants() {
    if (phasing_variant_layout_ == nullptr) return;
    const auto input = without_no_calls(classified_input(current_query_text_, historical_query_text_), no_call_keys_);
    // Rebuild only when the list changed, so typing elsewhere keeps the cards.
    QStringList keys;
    for (const auto& item : input.variants) keys << VisualizationPanel::variant_key(item.query);
    QStringList existing;
    for (const auto& choice : phasing_choices_) existing << choice.key;
    // Normalized keys preserve selection, but the display and submitted
    // coordinates must still follow edits to padding or annotations.
    if (keys == existing && !phasing_choices_.empty()
        && std::equal(input.variants.begin(), input.variants.end(), phasing_choices_.begin(), [](const auto& item, const auto& choice) {
            return item.query.source_text == choice.query.source_text && item.origin == choice.origin;
        })) {
        update_phasing_selection();
        return;
    }
    while (phasing_variant_layout_->count() > 0) {
        auto* item = phasing_variant_layout_->takeAt(0);
        delete item->widget();
        delete item;
    }
    phasing_choices_.clear();
    if (input.variants.empty()) {
        phasing_variant_layout_->addWidget(muted_label(
            "Enter variants under Current or Historical variants in the VAF workspace to phase them here.",
            phasing_variant_container_));
    }
    for (const auto& item : input.variants) {
        const auto key = VisualizationPanel::variant_key(item.query);
        if (std::any_of(phasing_choices_.begin(), phasing_choices_.end(), [&](const auto& c) { return c.key == key; })) continue;
        const auto data = variant_card_data(item.query, item.origin, {});
        auto* card = new QFrame(phasing_variant_container_);
        card->setObjectName("SampleCard");
        auto* layout = new QHBoxLayout(card);
        layout->setContentsMargins(12, 8, 12, 8);
        layout->setSpacing(10);
        auto* box = new QCheckBox(data.title, card);
        box->setObjectName("PhasingChoice");
        box->setChecked(phasing_checked_keys_.contains(key));
        layout->addWidget(box);
        auto* coordinates = muted_label(data.coordinates.isEmpty() ? QString() : data.coordinates, card);
        coordinates->setWordWrap(false);
        if (!data.coordinates_tooltip.isEmpty()) coordinates->setToolTip(data.coordinates_tooltip);
        layout->addWidget(coordinates);
        if (!data.variant_type.isEmpty()) layout->addWidget(role_label(data.variant_type, "Pill", card));
        layout->addWidget(role_label(item.origin == VariantOrigin::current ? "Current only"
                                         : item.origin == VariantOrigin::historical ? "Historical only" : "Both",
                                     item.origin == VariantOrigin::current ? "CategoryCurrent"
                                         : item.origin == VariantOrigin::historical ? "CategoryHistorical" : "CategoryBoth",
                                     card));
        layout->addStretch(1);
        connect(box, &QCheckBox::toggled, this, [this, key](const bool checked) {
            phasing_checked_keys_.removeAll(key);
            if (checked) phasing_checked_keys_.append(key);
            update_phasing_selection();
        });
        phasing_variant_layout_->addWidget(card);
        phasing_choices_.push_back({item.query, item.origin, key, box});
    }
    update_phasing_selection();
}

void MainWindow::refresh_edited_variants() {
    render_external_resources();
    refresh_phasing_variants();
    schedule_viewer_update();
    refresh_outdated_notes();
    refresh_narrative();
}

void MainWindow::refresh_narrative() {
    // A running variant calculation rewrites the narrative when it finishes.
    if (!result_variants_.empty() && !(watcher_.isRunning() && run_kind_ == RunKind::variants)) update_comparison_narrative();
}

bool MainWindow::settings_changed(const RunKind kind) const {
    if (kind == RunKind::variants ? result_variants_.empty()
        : kind == RunKind::disease_panel ? disease_panel_run_bams_.isEmpty() : phase_run_bams_.isEmpty()) return false;
    // Leave out what does not affect these results.
    const auto relevant = [kind](FilterSettings values) {
        if (values.molecule_mode != MoleculeMode::selected_tag) values.molecule_tag.clear();
        if (kind != RunKind::phasing) {
            values.minimum_phasing_support = 0;
            values.maximum_phasing_conflict_fraction = 0.0;
        }
        return values;
    };
    return relevant(filters()) != relevant(kind == RunKind::variants ? result_filters_
        : kind == RunKind::disease_panel ? disease_panel_filters_ : phase_filters_);
}

QString MainWindow::outdated_reason(const RunKind kind) const {
    const bool settings = settings_changed(kind);
    const bool variants = kind == RunKind::variants && !result_variants_.empty() && !entered_variants_unchanged();
    if (!settings && !variants) return {};
    return QString("%1 changed after this calculation.")
        .arg(settings && variants ? "The variant lists and the settings were" : variants ? "The variant lists were" : "The settings were");
}

void MainWindow::refresh_outdated_notes() {
    const auto show = [this](QLabel* label, const RunKind kind, const QString& remedy, const bool has_rows = true) {
        // The results of a run in progress replace these.
        const auto reason = !has_rows || (watcher_.isRunning() && run_kind_ == kind) ? QString() : outdated_reason(kind);
        label->setText(reason.isEmpty() ? QString() : reason + ' ' + remedy);
        label->setVisible(!reason.isEmpty());
    };
    show(results_outdated_label_, RunKind::variants, "Click Calculate VAFs to update these results.");
    show(disease_panel_outdated_label_, RunKind::disease_panel, "Click Run disease panel to update these results.");
    show(phasing_outdated_label_, RunKind::phasing, "Click Try phasing to update these results.",
         phasing_empty_label_->isHidden());
}

bool MainWindow::entered_variants_unchanged() const {
    const auto described = [](const std::vector<ClassifiedVariant>& variants) {
        QStringList lines;
        for (const auto& item : variants) {
            lines << QString::number(static_cast<int>(item.origin)) + '\t' + QString::fromStdString(item.query.source_text);
        }
        lines.sort();
        return lines;
    };
    return described(classified_input(current_query_text_, historical_query_text_).variants) == described(result_variants_);
}

void MainWindow::update_phasing_selection() {
    if (phasing_selection_label_ == nullptr) return;
    filter_phasing_results();
    const auto checked = checked_phasing_variants().size();
    const auto pairs = checked < 2 ? 0 : checked * (checked - 1) / 2;
    phasing_selection_label_->setText(phasing_choices_.empty() ? QString("No variants entered.")
        : checked < 2 ? QString("%1 of %2 variant(s) checked. Check at least two to phase.").arg(checked).arg(phasing_choices_.size())
        : QString("%1 of %2 variant(s) checked · %3 pair(s) to phase in each BAM.")
            .arg(checked).arg(phasing_choices_.size()).arg(pairs));
    phasing_run_button_->setEnabled(!busy() && checked >= 2);
    phasing_clear_selection_->setEnabled(checked > 0);
    phasing_select_same_gene_->setEnabled(!phasing_choices_.empty());
}

void MainWindow::render_phasing() {
    if (phasing_matrix_ == nullptr) return;
    phasing_results_->setRowCount(0);
    phasing_matrix_->clear();
    phasing_matrix_->setRowCount(0);
    phasing_matrix_->setColumnCount(0);

    // The grid: one row per checked pair, one column per BAM (current first).
    const auto bams = display_bam_order(phase_run_bams_);
    struct PairRow { VariantQuery first; VariantQuery second; };
    std::vector<PairRow> pairs;
    for (std::size_t first = 0; first < phase_run_variants_.size(); ++first) {
        for (std::size_t second = first + 1; second < phase_run_variants_.size(); ++second) {
            if (is_no_call(phase_run_variants_[first]) || is_no_call(phase_run_variants_[second])) continue;
            pairs.push_back({phase_run_variants_[first], phase_run_variants_[second]});
        }
    }
    const auto find_phase = [&](const PairRow& pair, const QString& bam) -> const PhaseEvidence* {
        for (std::size_t index = 0; index < phase_results_.size(); ++index) {
            if (phase_result_bam_paths_[static_cast<qsizetype>(index)] != bam) continue;
            const auto& phase = phase_results_[index];
            if ((same_genomic_allele(phase.first, pair.first) && same_genomic_allele(phase.second, pair.second))
                || (same_genomic_allele(phase.first, pair.second) && same_genomic_allele(phase.second, pair.first))) {
                return &phase;
            }
        }
        return nullptr;
    };
    QStringList headers{"Variant pair"};
    for (const auto& bam : bams) {
        const bool current = !current_bam_path_.isEmpty() && bam == current_bam_path_;
        headers << (current ? "Current · " : "Historical · ") + compact_label(bam_label(bam), phasing_matrix_->font());
    }
    phasing_matrix_->setColumnCount(static_cast<int>(headers.size()));
    phasing_matrix_->setHorizontalHeaderLabels(headers);
    for (int column = 1; column < headers.size(); ++column) {
        phasing_matrix_->horizontalHeaderItem(column)->setToolTip(sanitized_resource_uri(bams[column - 1]));
    }
    for (const auto& pair : pairs) {
        const int row = phasing_matrix_->rowCount();
        phasing_matrix_->insertRow(row);
        auto* name = new QTableWidgetItem(display_query(pair.first) + "  ↔  " + display_query(pair.second));
        name->setTextAlignment(Qt::AlignVCenter | Qt::AlignLeft);
        name->setData(pair_keys_role, pair_keys(pair.first, pair.second));
        phasing_matrix_->setItem(row, 0, name);
        for (qsizetype column = 0; column < bams.size(); ++column) {
            const auto* phase = find_phase(pair, bams[column]);
            QTableWidgetItem* cell = nullptr;
            if (phase == nullptr) {
                cell = new QTableWidgetItem("—");
                cell->setToolTip("No result: the run was stopped, or this BAM was not phased.");
            } else {
                const auto& counts = phase->counts;
                cell = new QTableWidgetItem(phase_finding_name(phase->classification));
                cell->setData(Qt::UserRole, static_cast<int>(phase->classification));
                cell->setToolTip(phase_interpretation(*phase)
                    + QString("\n%1 informative molecule(s): ALT/ALT %2 · ALT/REF %3 · REF/ALT %4 · REF/REF %5")
                        .arg(counts.informative_molecules()).arg(counts.alternate_alternate).arg(counts.alternate_reference)
                        .arg(counts.reference_alternate).arg(counts.reference_reference));
            }
            cell->setTextAlignment(Qt::AlignCenter);
            phasing_matrix_->setItem(row, static_cast<int>(column) + 1, cell);
        }
        phasing_matrix_->setRowHeight(row, 36);
    }
    phasing_matrix_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    phasing_matrix_->horizontalHeader()->setSectionResizeMode(0, QHeaderView::Stretch);

    std::vector<std::size_t> phase_order(phase_results_.size());
    for (std::size_t index = 0; index < phase_order.size(); ++index) phase_order[index] = index;
    std::sort(phase_order.begin(), phase_order.end(), [this](const std::size_t left, const std::size_t right) {
        const auto& left_path = phase_result_bam_paths_[static_cast<qsizetype>(left)];
        const auto& right_path = phase_result_bam_paths_[static_cast<qsizetype>(right)];
        const bool left_current = !current_bam_path_.isEmpty() && left_path == current_bam_path_;
        const bool right_current = !current_bam_path_.isEmpty() && right_path == current_bam_path_;
        if (left_current != right_current) return left_current;
        const auto left_bam = bam_label(left_path).toCaseFolded();
        const auto right_bam = bam_label(right_path).toCaseFolded();
        if (left_bam != right_bam) return left_bam < right_bam;
        const auto& left_phase = phase_results_[left];
        const auto& right_phase = phase_results_[right];
        return std::tie(left_phase.gene, left_phase.first.position, left_phase.second.position)
            < std::tie(right_phase.gene, right_phase.first.position, right_phase.second.position);
    });

    for (const auto source_row : phase_order) {
        const auto& phase = phase_results_[source_row];
        if (is_no_call(phase.first) || is_no_call(phase.second)) continue;
        const auto& bam_path = phase_result_bam_paths_[static_cast<qsizetype>(source_row)];
        const bool current_bam = !current_bam_path_.isEmpty() && bam_path == current_bam_path_;
        const int row = phasing_results_->rowCount();
        phasing_results_->insertRow(row);
        const auto distance = phase.genomic_distance < 0
            ? QString("N/A") : QString::number(phase.genomic_distance) + " bp";
        const auto pair = display_query(phase.first) + "  ↔  " + display_query(phase.second);
        const QList<QString> values{current_bam ? "Current" : "Historical",
            compact_label(bam_label(bam_path), phasing_results_->font()), QString::fromStdString(phase.gene), pair,
            distance, display_phase_name(phase.classification), QString::number(phase.counts.informative_molecules()),
            QString::number(phase.counts.alternate_alternate), QString::number(phase.counts.alternate_reference),
            QString::number(phase.counts.reference_alternate), QString::number(phase.counts.reference_reference)};
        const auto diagnostic = QString("%1\nDirect physical linkage: %2\nMolecule grouping: %3\n"
                                        "Discordant: %4 (%5%)\nNon-informative molecules: %6\nReads missing selected tag: %7")
            .arg(QString::fromStdString(phase.reason))
            .arg(phase.direct_phasing_possible ? "yes" : "no")
            .arg(QString::fromStdString(phase.molecule_tag_used))
            .arg(phase.discordant_molecules)
            .arg(phase.discordant_fraction * 100.0, 0, 'f', 1)
            .arg(phase.counts.noninformative_molecules)
            .arg(phase.reads_missing_molecule_tag);
        for (int column = 0; column < values.size(); ++column) {
            auto* item = new QTableWidgetItem(values[column]);
            item->setTextAlignment(column >= 4 ? Qt::AlignCenter : Qt::AlignVCenter | Qt::AlignLeft);
            if (column == 0) item->setData(Qt::UserRole, current_bam);
            if (column == 0) item->setData(pair_keys_role, pair_keys(phase.first, phase.second));
            if (column == 1) item->setToolTip(sanitized_resource_uri(bam_path));
            if (column >= 3) item->setToolTip(diagnostic);
            phasing_results_->setItem(row, column, item);
        }
    }

    dev_local_phasing_results_->setRowCount(0);
    std::vector<std::size_t> local_order(dev_local_phase_results_.size());
    for (std::size_t index = 0; index < local_order.size(); ++index) local_order[index] = index;
    std::sort(local_order.begin(), local_order.end(), [this](const std::size_t left, const std::size_t right) {
        const auto& left_path = dev_local_phase_result_bam_paths_[static_cast<qsizetype>(left)];
        const auto& right_path = dev_local_phase_result_bam_paths_[static_cast<qsizetype>(right)];
        const bool left_current = !current_bam_path_.isEmpty() && left_path == current_bam_path_;
        const bool right_current = !current_bam_path_.isEmpty() && right_path == current_bam_path_;
        if (left_current != right_current) return left_current;
        const auto left_bam = bam_label(left_path).toCaseFolded();
        const auto right_bam = bam_label(right_path).toCaseFolded();
        if (left_bam != right_bam) return left_bam < right_bam;
        const auto& left_phase = dev_local_phase_results_[left];
        const auto& right_phase = dev_local_phase_results_[right];
        return std::tie(left_phase.gene, left_phase.first.position, left_phase.second.position)
            < std::tie(right_phase.gene, right_phase.first.position, right_phase.second.position);
    });
    for (const auto source_row : local_order) {
        const auto& phase = dev_local_phase_results_[source_row];
        if (is_no_call(phase.first) || is_no_call(phase.second)) continue;
        const auto& bam_path = dev_local_phase_result_bam_paths_[static_cast<qsizetype>(source_row)];
        const bool current_bam = !current_bam_path_.isEmpty() && bam_path == current_bam_path_;
        const int row = dev_local_phasing_results_->rowCount();
        dev_local_phasing_results_->insertRow(row);
        const auto pair = display_query(phase.first) + "  ↔  " + display_query(phase.second);
        const QList<QString> values{current_bam ? "Current" : "Historical",
            compact_label(bam_label(bam_path), dev_local_phasing_results_->font()),
            phase.gene.empty() ? "Unannotated" : QString::fromStdString(phase.gene), pair,
            display_dev_local_phase_name(phase.classification), QString::number(phase.discovered_snps),
            QString::number(phase.common_snps), QString::number(phase.supporting_chains),
            phase.chain_description.empty() ? "—" : QString::fromStdString(phase.chain_description)};
        const auto diagnostic = QString("%1\nTumor ALT anchors only: yes\nHigh-confidence rare markers: %2\n"
                                        "High-confidence common markers: %3\nSupported chains: %4\n"
                                        "Common same-haplotype evidence cannot call cis: yes\nMolecule grouping: %5\n"
                                        "Reads missing selected tag: %6")
            .arg(QString::fromStdString(phase.reason)).arg(phase.discovered_snps)
            .arg(phase.common_snps).arg(phase.supporting_chains).arg(QString::fromStdString(phase.molecule_tag_used))
            .arg(phase.reads_missing_molecule_tag);
        for (int column = 0; column < values.size(); ++column) {
            auto* item = new QTableWidgetItem(values[column]);
            item->setTextAlignment(column >= 4 && column <= 7 ? Qt::AlignCenter : Qt::AlignVCenter | Qt::AlignLeft);
            if (column == 0) item->setData(Qt::UserRole, current_bam);
            if (column == 0) item->setData(pair_keys_role, pair_keys(phase.first, phase.second));
            if (column == 1) item->setToolTip(sanitized_resource_uri(bam_path));
            if (column == 4) item->setData(Qt::UserRole, static_cast<int>(phase.classification));
            if (column >= 3) item->setToolTip(diagnostic);
            dev_local_phasing_results_->setItem(row, column, item);
        }
    }
    filter_phasing_results();
    apply_theme_colors();
}

// Shows the results of the pairs that are still entered and checked, and hides the others.
void MainWindow::filter_phasing_results() {
    if (phasing_matrix_ == nullptr) return;
    QSet<QString> checked;
    for (const auto& choice : phasing_choices_) if (choice.box->isChecked()) checked.insert(choice.key);
    const auto filter = [&checked](QTableWidget* table) {
        int shown = 0;
        for (int row = 0; row < table->rowCount(); ++row) {
            const auto keys = table->item(row, 0)->data(pair_keys_role).toStringList();
            const bool selected = std::all_of(keys.begin(), keys.end(), [&](const auto& key) { return checked.contains(key); });
            if (table->isRowHidden(row) == selected) table->setRowHidden(row, !selected);
            shown += selected ? 1 : 0;
        }
        return shown;
    };
    // How many cells of the shown rows hold a classification.
    const auto count = [](const QTableWidget* table, const int first_column, const int last_column, const int classification) {
        int found = 0;
        for (int row = 0; row < table->rowCount(); ++row) {
            for (int column = first_column; column <= last_column && !table->isRowHidden(row); ++column) {
                const auto value = table->item(row, column)->data(Qt::UserRole);
                found += value.isValid() && value.toInt() == classification ? 1 : 0;
            }
        }
        return found;
    };
    const int pairs = filter(phasing_matrix_);
    const int bams = phasing_matrix_->columnCount() - 1;
    const auto phased = [&](const PhaseClassification classification) {
        return count(phasing_matrix_, 1, bams, static_cast<int>(classification));
    };
    const auto chosen = static_cast<int>(checked.size());
    const int missing = chosen * (chosen - 1) / 2 - pairs;
    phasing_summary_->setText(QString(
        "%1 pair(s) in %2 BAM(s): %3 phased in cis, %4 phased in trans, %5 not resolved, and %6 not directly phaseable "
        "(no molecule covers both positions). Hover a cell for molecule counts.")
        .arg(pairs).arg(bams).arg(phased(PhaseClassification::cis)).arg(phased(PhaseClassification::trans))
        .arg(phased(PhaseClassification::indeterminate)).arg(phased(PhaseClassification::too_far_apart))
        + (missing > 0 ? QString(" %1 checked pair(s) have no result yet: click Try phasing.").arg(missing) : QString()));
    phasing_matrix_->setFixedHeight(std::min(420, 42 + pairs * 36));
    phasing_results_section_->setVisible(pairs > 0);
    const int rows = filter(phasing_results_);
    phasing_results_->setFixedHeight(std::min(420, 42 + rows * 32));
    phasing_title_->setVisible(rows > 0);
    phasing_results_->setVisible(rows > 0);

    const int local_rows = filter(dev_local_phasing_results_);
    const auto inferred = [&](const DevLocalPhaseClassification classification) {
        return count(dev_local_phasing_results_, 4, 4, static_cast<int>(classification));
    };
    dev_local_phasing_summary_->setText(QString(
        "Experimental tumor-context inference: %1 cis-linked through rare positive barcodes, %2 trans through opposite "
        "common-marker haplotypes, and %3 unresolved. Common same-haplotype linkage never produces a cis call.")
        .arg(inferred(DevLocalPhaseClassification::cis)).arg(inferred(DevLocalPhaseClassification::trans))
        .arg(inferred(DevLocalPhaseClassification::unresolved)));
    dev_local_phasing_results_->setFixedHeight(std::min(330, 42 + local_rows * 38));
    dev_local_phasing_section_->setVisible(local_rows > 0);
    phasing_empty_label_->setVisible(pairs == 0 && rows == 0 && local_rows == 0);
    refresh_outdated_notes();
}

void MainWindow::start_live_results(const std::vector<ClassifiedVariant>& variants, const QStringList& bams) {
    // Replace the previous results with one waiting card per entered variant.
    while (sample_results_layout_->count() > 0) {
        auto* item = sample_results_layout_->takeAt(0);
        delete item->widget();
        delete item;
    }
    result_tables_.clear();
    live_cards_.clear();
    variant_results_view_ = new QWidget(sample_results_container_);
    auto* cards = new QVBoxLayout(variant_results_view_);
    cards->setContentsMargins(0, 0, 0, 0);
    cards->setSpacing(10);
    sample_results_view_ = new QWidget(sample_results_container_);
    auto* sample_layout = new QVBoxLayout(sample_results_view_);
    sample_layout->setContentsMargins(0, 0, 0, 0);
    sample_layout->addWidget(muted_label(
        "Per-sample tables appear when the calculation finishes. Switch to By variant to watch results arrive.",
        sample_results_view_));
    sample_results_layout_->addWidget(variant_results_view_);
    sample_results_layout_->addWidget(sample_results_view_);
    variant_results_view_->setVisible(results_by_variant_);
    sample_results_view_->setVisible(!results_by_variant_);

    live_run_bams_ = bams;
    live_display_bams_ = display_bam_order(bams);
    if (variants.empty()) {
        cards->addWidget(muted_label("No entered variants to calculate.", variant_results_view_));
    }
    for (const auto& variant : variants) {
        const auto key = VisualizationPanel::variant_key(variant.query);
        if (live_cards_.contains(key)) continue;
        auto data = variant_card_data(variant.query, variant.origin, live_display_bams_);
        data.no_call = no_call_keys_.contains(key);
        data.toggle_no_call = [this, query = variant.query](const bool checked) { set_no_call(query, checked); };
        auto* card = new VariantCard(data, dark_mode_, variant_results_view_);
        cards->addWidget(card);
        live_cards_[key].append(card);
        no_call_views_.push_back({key, card, nullptr});
    }
    progress_->setRange(0, 0);  // Busy until the worker knows how many jobs there are.
    progress_->setFormat("%v / %m");
    progress_->setVisible(true);
    stop_button_->setText("Stop");
    stop_button_->setEnabled(true);
    stop_button_->setVisible(true);
    live_timer_->start();
}

void MainWindow::start_live_disease_panel(const QStringList& bams) {
    live_cards_.clear();
    live_run_bams_ = bams;
    live_display_bams_ = display_bam_order(bams);
    render_disease_panel(true);
    disease_panel_progress_->setRange(0, 0);  // Busy until the worker knows how many jobs there are.
    disease_panel_progress_->setFormat("%v / %m");
    disease_panel_progress_->setVisible(true);
    disease_panel_stop_button_->setText("Stop");
    disease_panel_stop_button_->setEnabled(true);
    disease_panel_stop_button_->setVisible(true);
    live_timer_->start();
}

void MainWindow::start_live_phasing() {
    live_cards_.clear();
    phasing_progress_->setRange(0, 0);  // Busy until the worker knows how many jobs there are.
    phasing_progress_->setFormat("%v / %m");
    phasing_progress_->setVisible(true);
    phasing_stop_button_->setText("Stop");
    phasing_stop_button_->setEnabled(true);
    phasing_stop_button_->setVisible(true);
    live_timer_->start();
}

void MainWindow::drain_live_results() {
    if (!live_run_) return;
    std::vector<LiveUpdate> updates;
    {
        std::lock_guard lock(live_run_->mutex);
        updates.swap(live_run_->updates);
    }
    for (auto& update : updates) {
        const auto cards = live_cards_.value(update.variant_key);
        const auto row = live_display_bams_.indexOf(live_run_bams_.value(static_cast<qsizetype>(update.source_index)));
        if (cards.isEmpty() || row < 0) continue;
        auto sample = cards.front()->sample(static_cast<int>(row));
        if (update.evidence) {
            fill_card_sample(sample, *update.evidence);
        } else if (!update.skipped.isEmpty()) {
            sample.state = SampleState::skipped;
            sample.note = update.skipped;
        } else if (update.stopped) {
            sample.state = SampleState::skipped;
            sample.note = "Stopped: calculation was stopped before this BAM was looked up";
        } else {
            sample.state = SampleState::not_evaluated;
            sample.note = "No result: " + update.error;
        }
        for (auto* card : cards) card->set_sample(static_cast<int>(row), sample);
    }

    const bool panel_run = run_kind_ == RunKind::disease_panel;
    const bool phasing_run = run_kind_ == RunKind::phasing;
    auto* progress = panel_run ? disease_panel_progress_ : phasing_run ? phasing_progress_ : progress_;
    const int total = live_run_->total.load();
    if (total > 0) {
        progress->setRange(0, total);
        progress->setValue(std::min(total, live_run_->completed.load()));
    }
    if (phasing_run) {
        phasing_status_->setText(QString("%1… %2 of %3 phasing job(s) complete")
            .arg(live_run_->cancelled.load() ? "Stopping, keeping finished results" : "Phasing")
            .arg(live_run_->phasing_completed.load()).arg(live_run_->phasing_total.load()));
        return;
    }
    // Every card of a variant fills in together, so the first one stands for it.
    int variants_done = 0;
    for (const auto& cards : std::as_const(live_cards_)) variants_done += cards.front()->waiting_rows() == 0 ? 1 : 0;
    int bams_done = 0;
    for (int row = 0; row < live_display_bams_.size(); ++row) {
        const bool done = std::none_of(live_cards_.cbegin(), live_cards_.cend(), [row](const QList<VariantCard*>& cards) {
            return cards.front()->waiting(row);
        });
        bams_done += done ? 1 : 0;
    }
    QString text = QString("%1… %2 of %3 %4 complete · %5 of %6 BAM(s) complete")
        .arg(live_run_->cancelled.load() ? "Stopping, keeping finished results" : "Calculating")
        .arg(variants_done).arg(live_cards_.size()).arg(panel_run ? "hotspot(s)" : "variant(s)")
        .arg(bams_done).arg(live_display_bams_.size());
    if (const int skipped = live_run_->skipped.load(); skipped > 0) {
        text += QString(" · %1 historical lookup(s) skipped").arg(skipped);
    }
    (panel_run ? disease_panel_status_ : status_)->setText(text);
}

QStringList MainWindow::display_bam_order(QStringList bams) const {
    bams.removeDuplicates();
    // Current first, then historical by name.
    std::stable_sort(bams.begin(), bams.end(), [this](const QString& left, const QString& right) {
        const bool left_current = !current_bam_path_.isEmpty() && left == current_bam_path_;
        const bool right_current = !current_bam_path_.isEmpty() && right == current_bam_path_;
        if (left_current != right_current) return left_current;
        return bam_label(left).toCaseFolded() < bam_label(right).toCaseFolded();
    });
    return bams;
}

namespace {

}  // namespace

VariantCardData MainWindow::variant_card_data(const VariantQuery& query, const VariantOrigin origin, const QStringList& bams,
                                              const QString& set_hint) {
    VariantCardData card;
    const auto locus = QString::fromStdString(query.contig) + ':' + QLocale(QLocale::English).toString(
        static_cast<qlonglong>(query.position + 1)) + ' ';
    const auto genomic = locus + card_allele(query.reference) + '>' + card_allele(query.alternate);
    card.coordinates_tooltip = locus + QString::fromStdString(query.reference) + '>' + QString::fromStdString(query.alternate);
    if (!query.gene.empty()) {
        card.title = QString::fromStdString(query.gene);
        if (!query.protein_change.empty()) card.title += ' ' + QString::fromStdString(query.protein_change);
        else if (!query.coding_change.empty()) card.title += ' ' + QString::fromStdString(query.coding_change);
        QStringList details{genomic};
        if (!query.coding_change.empty()) {
            details.push_back((query.transcript.empty() ? QString() : QString::fromStdString(query.transcript) + ':')
                + QString::fromStdString(query.coding_change));
        }
        card.coordinates = details.join("  ·  ");
    } else {
        card.title = genomic;
    }
    // The panel's generic "hotspot" type adds nothing to the Panel hotspot badge.
    if (query.variant_type != "hotspot") card.variant_type = QString::fromStdString(query.variant_type);
    card.origin = origin;
    card.copy_identifier = [this, query] {
        QApplication::clipboard()->setText(QString::fromStdString(external_variant_identifier(query)));
        status_->setText("Copied structured variant identifier.");
    };
    card.open_external = [this, query] { select_external_variant(query); };
    for (const auto& bam_path : bams) {
        VariantCardSample sample;
        sample.bam_name = bam_label(bam_path);
        sample.bam_tooltip = sanitized_resource_uri(bam_path);
        sample.current = !current_bam_path_.isEmpty() && bam_path == current_bam_path_;
        sample.open_igv = [this, query, bam_path, set_hint] { show_in_viewer(query, bam_path, set_hint); };
        card.samples.push_back(std::move(sample));
    }
    return card;
}

void MainWindow::fill_card_sample(VariantCardSample& sample, const VariantEvidence& evidence) const {
    const auto& count = evidence.counts;
    sample.state = SampleState::evaluated;
    sample.present = evidence_present(evidence);
    sample.alternate_reads = count.alternate_reads;
    sample.reference_reads = count.reference_reads;
    sample.other_reads = count.other_reads;
    if (count.depth() == 0 && count.alternate_reads_outside_vaf > 0) sample.note = outside_vaf_label(count);
    sample.read_vaf = count.allele_fraction();
    sample.alternate_forward = count.alternate_forward_reads;
    sample.alternate_reverse = count.alternate_reverse_reads;
    sample.molecules_available = evidence.molecule_counts_available;
    sample.alternate_molecules = count.alternate_molecules;
    sample.reference_molecules = count.reference_molecules;
    sample.other_molecules = count.other_molecules;
    sample.molecule_vaf = count.molecule_allele_fraction();
    sample.diagnostic = QString("%1 overlapping alignment(s)\n%2 excluded by mapping quality or alignment flags\n"
                                "%3 without a callable allele\n%4 below baseQ %5\n%6 counted as REF, ALT, or OTHER/N")
        .arg(evidence.overlapping_alignments)
        .arg(evidence.filtered_alignments)
        .arg(evidence.uncallable_alignments)
        .arg(evidence.low_base_quality_alignments)
        .arg(evidence.minimum_base_quality)
        .arg(count.depth());
    if (count.alternate_reads_outside_vaf > 0) sample.diagnostic += "\n" + outside_vaf_label(count);
    sample.caution = QString::fromStdString(evidence_caution(count));
    if (!evidence.molecule_tag_used.empty()) sample.diagnostic += "\n" + QString::fromStdString(evidence.molecule_tag_used);
}

void MainWindow::render_variant_cards(QVBoxLayout* layout) {
    QStringList bams = result_run_bams_;
    bams.append(result_bam_paths_);
    bams = display_bam_order(bams);

    // Variants in the order they were analysed, each with its evidence per BAM.
    struct Group {
        VariantQuery query;
        VariantOrigin origin{};
        QString key;
        std::map<QString, const VariantEvidence*> by_bam;
    };
    std::vector<Group> groups;
    std::map<QString, std::size_t> group_index;
    for (std::size_t index = 0; index < last_batch_.results.size(); ++index) {
        const auto* evidence = std::get_if<VariantEvidence>(&last_batch_.results[index]);
        if (evidence == nullptr) continue;
        const auto key = VisualizationPanel::variant_key(evidence->query);
        auto found = group_index.find(key);
        if (found == group_index.end()) {
            found = group_index.emplace(key, groups.size()).first;
            groups.push_back({evidence->query, result_variant_origins_[index], key, {}});
        }
        groups[found->second].by_bam.emplace(result_bam_paths_[static_cast<qsizetype>(index)], evidence);
    }
    if (groups.empty()) {
        layout->addWidget(muted_label("No variant evidence rows were returned.", variant_results_view_));
        return;
    }

    for (const auto& group : groups) {
        auto card = variant_card_data(group.query, group.origin, bams);
        card.no_call = no_call_keys_.contains(group.key);
        card.toggle_no_call = [this, query = group.query](const bool checked) { set_no_call(query, checked); };
        for (qsizetype row = 0; row < bams.size(); ++row) {
            auto& sample = card.samples[static_cast<std::size_t>(row)];
            const auto found = group.by_bam.find(bams[row]);
            if (found != group.by_bam.end()) {
                fill_card_sample(sample, *found->second);
                continue;
            }
            const auto skip = result_skips_.find(group.key + '\t' + bams[row]);
            sample.state = skip != result_skips_.end() ? SampleState::skipped : SampleState::not_evaluated;
            if (skip != result_skips_.end()) {
                sample.note = *skip;
            } else if (const auto failure = result_failures_.find(group.key + '\t' + bams[row]); failure != result_failures_.end()) {
                sample.note = "No result: " + *failure;
            }
        }
        auto* widget = new VariantCard(card, dark_mode_, variant_results_view_);
        layout->addWidget(widget);
        no_call_views_.push_back({group.key, widget, nullptr});
    }
}

void MainWindow::render_results() {
    live_cards_.clear();
    while (sample_results_layout_->count() > 0) {
        auto* item = sample_results_layout_->takeAt(0);
        delete item->widget();
        delete item;
    }
    result_tables_.clear();
    variant_results_view_ = new QWidget(sample_results_container_);
    auto* variant_view_layout = new QVBoxLayout(variant_results_view_);
    variant_view_layout->setContentsMargins(0, 0, 0, 0);
    variant_view_layout->setSpacing(10);
    sample_results_view_ = new QWidget(sample_results_container_);
    auto* sample_view_layout = new QVBoxLayout(sample_results_view_);
    sample_view_layout->setContentsMargins(0, 0, 0, 0);
    sample_view_layout->setSpacing(10);
    sample_results_layout_->addWidget(variant_results_view_);
    sample_results_layout_->addWidget(sample_results_view_);
    variant_results_view_->setVisible(results_by_variant_);
    sample_results_view_->setVisible(!results_by_variant_);
    no_call_views_.clear();

    const auto order = result_display_order();
    QString active_bam;
    QTableWidget* active_table = nullptr;
    const QStringList result_headers{"Classification", "Variant", "Evidence", "ALT reads", "REF reads", "VAF",
        "ALT mol.", "REF mol.", "Mol. VAF", "Other/N", "Ambig.", "F / R", "Actions"};
    const QStringList result_header_tips{"Relationship to the current and historical call sets", "Variant",
        "Whether any alternate read or molecule evidence was observed", "Alternate-supporting reads",
        "Reference-supporting reads", "Read variant allele frequency", "Alternate-supporting molecules",
        "Reference-supporting molecules", "Molecule variant allele frequency", "OTHER/N reads",
        "Ambiguous molecules", "ALT forward / reverse reads",
        "Copy the identifier, open IGV, review external resources, or suppress the variant with NOCALL"};
    for (const auto source_row : order) {
        const auto* evidence = std::get_if<VariantEvidence>(&last_batch_.results[source_row]);
        if (evidence == nullptr) continue;
        const auto bam_index = static_cast<qsizetype>(source_row);
        const auto& bam_path = result_bam_paths_[bam_index];
        const bool current_bam = !current_bam_path_.isEmpty() && bam_path == current_bam_path_;
        const auto origin = result_variant_origins_[source_row];
        if (active_table == nullptr || active_bam != bam_path) {
            active_bam = bam_path;
            auto* sample_card = new QFrame(sample_results_view_);
            sample_card->setObjectName("SampleCard");
            auto* sample_layout = new QVBoxLayout(sample_card);
            sample_layout->setContentsMargins(12, 10, 12, 12);
            sample_layout->setSpacing(8);
            auto* sample_header = new QHBoxLayout();
            auto* sample_name = new QLabel(bam_label(bam_path), sample_card);
            sample_name->setObjectName("SampleName");
            sample_name->setToolTip(sanitized_resource_uri(bam_path));
            sample_header->addWidget(sample_name);
            sample_header->addStretch(1);
            sample_header->addWidget(role_label(current_bam ? "Current sample" : "Historical sample",
                current_bam ? "CurrentRole" : "HistoricalRole", sample_card));
            sample_layout->addLayout(sample_header);
            auto* source = muted_label(sanitized_resource_uri(bam_path), sample_card);
            source->setTextInteractionFlags(Qt::TextSelectableByMouse);
            sample_layout->addWidget(source);
            active_table = new QTableWidget(sample_card);
            active_table->setObjectName("EvidenceTable");
            active_table->setColumnCount(result_headers.size());
            active_table->setHorizontalHeaderLabels(result_headers);
            for (int column = 0; column < result_header_tips.size(); ++column) {
                active_table->horizontalHeaderItem(column)->setToolTip(result_header_tips[column]);
            }
            active_table->setAlternatingRowColors(true);
            active_table->setSelectionBehavior(QAbstractItemView::SelectRows);
            active_table->setSelectionMode(QAbstractItemView::SingleSelection);
            active_table->setEditTriggers(QAbstractItemView::NoEditTriggers);
            active_table->setShowGrid(false);
            active_table->verticalHeader()->setVisible(false);
            active_table->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
            active_table->horizontalHeader()->setSectionResizeMode(1, QHeaderView::ResizeToContents);
            active_table->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);
            active_table->setVerticalScrollBarPolicy(Qt::ScrollBarAsNeeded);
            active_table->horizontalHeader()->setSectionResizeMode(result_headers.size() - 1, QHeaderView::Fixed);
            active_table->horizontalHeader()->resizeSection(result_headers.size() - 1, 280);
            active_table->setMinimumHeight(90);
            active_table->setMaximumHeight(390);
            sample_layout->addWidget(active_table);
            sample_view_layout->addWidget(sample_card);
            result_tables_.push_back(active_table);
        }
        const int row = active_table->rowCount();
        active_table->insertRow(row);
        const auto& count = evidence->counts;
        const auto caution = QString::fromStdString(evidence_caution(count));
        const QList<QString> values{variant_origin_label(origin), short_query(evidence->query),
            count.informative_read_depth() > 0 && count.mostly_neither_allele() ? "Check REF"
                : evidence_present(*evidence) ? count.alternate_reads > 0 || count.alternate_molecules > 0 ? "Present" : "Present, not in VAF"
                : count.informative_read_depth() > 0 ? "Not detected" : "No informative evidence",
            QString::number(count.alternate_reads), QString::number(count.reference_reads),
            count.informative_read_depth() > 0 ? percent(count.allele_fraction()) : "N/A",
            evidence->molecule_counts_available ? QString::number(count.alternate_molecules) : "N/A",
            evidence->molecule_counts_available ? QString::number(count.reference_molecules) : "N/A",
            evidence->molecule_counts_available && count.molecule_depth() > 0 ? percent(count.molecule_allele_fraction()) : "N/A",
            QString::number(count.other_reads),
            evidence->molecule_counts_available ? QString::number(count.other_molecules) : "N/A",
            QString("%1 / %2").arg(count.alternate_forward_reads).arg(count.alternate_reverse_reads)};
        auto diagnostic = QString("%1 overlapping alignment(s)\n%2 excluded by mapping quality or alignment flags\n"
                                        "%3 without a callable allele\n%4 below baseQ %5\n%6 counted as REF, ALT, or OTHER/N")
            .arg(evidence->overlapping_alignments)
            .arg(evidence->filtered_alignments)
            .arg(evidence->uncallable_alignments)
            .arg(evidence->low_base_quality_alignments)
            .arg(evidence->minimum_base_quality)
            .arg(count.depth());
        if (count.alternate_reads_outside_vaf > 0) diagnostic += "\n" + outside_vaf_label(count);
        if (!caution.isEmpty()) diagnostic.prepend(caution + "\n\n");
        diagnostic.prepend(display_query(evidence->query) + "\n\n");
        for (int column = 0; column < values.size(); ++column) {
            auto* item = new QTableWidgetItem(values[column]);
            item->setTextAlignment(column >= 2 ? Qt::AlignCenter : Qt::AlignVCenter | Qt::AlignLeft);
            if (column == 0) item->setData(Qt::UserRole, static_cast<int>(origin));
            if (column == 1) item->setData(Qt::UserRole, VisualizationPanel::variant_key(evidence->query));
            if (column == 1 || (column >= 2 && column <= 9)) item->setToolTip(diagnostic);
            active_table->setItem(row, column, item);
        }
        auto* action_widget = new QWidget(active_table);
        auto* action_layout = new QHBoxLayout(action_widget);
        action_layout->setContentsMargins(2, 1, 2, 1);
        action_layout->setSpacing(4);
        auto* copy_button = new QPushButton("Copy", action_widget);
        copy_button->setToolTip("Copy only the structured genomic variant identifier");
        auto* igv_button = new QPushButton("IGV", action_widget);
        igv_button->setObjectName("IgvButton");
        igv_button->setToolTip("Show this variant in the Visualization tab, focused on this BAM");
        auto* external_button = new QPushButton("External", action_widget);
        external_button->setToolTip("Select this variant in the External resources tab");
        auto* no_call_button = new QPushButton("NOCALL", action_widget);
        no_call_button->setObjectName("NoCallButton");
        no_call_button->setCheckable(true);
        no_call_button->setToolTip("Suppress this variant: leave it out of the comparison narrative and the Phasing, "
                                   "Visualization, and External resources tabs. Click again to restore it.");
        action_layout->addWidget(copy_button);
        action_layout->addWidget(igv_button);
        action_layout->addWidget(external_button);
        action_layout->addWidget(no_call_button);
        const auto query = evidence->query;
        no_call_button->setChecked(is_no_call(query));
        connect(no_call_button, &QPushButton::toggled, this, [this, query](const bool checked) { set_no_call(query, checked); });
        no_call_views_.push_back({VisualizationPanel::variant_key(query), nullptr, no_call_button});
        connect(copy_button, &QPushButton::clicked, this, [this, query] {
            QApplication::clipboard()->setText(QString::fromStdString(external_variant_identifier(query)));
            status_->setText("Copied structured variant identifier.");
        });
        connect(igv_button, &QPushButton::clicked, this, [this, bam_path, query] {
            show_in_viewer(query, bam_path, "entered");
        });
        connect(external_button, &QPushButton::clicked, this, [this, query] { select_external_variant(query); });
        active_table->setCellWidget(row, result_headers.size() - 1, action_widget);
        auto* header = active_table->horizontalHeader();
        action_widget->ensurePolished();
        header->resizeSection(result_headers.size() - 1, std::max(header->sectionSize(result_headers.size() - 1), action_widget->sizeHint().width() + 8));
        active_table->setRowHeight(row, 38);
    }
    // Size each table once, after its rows are in: resizing per inserted row
    // re-measured every row of the content-sized columns each time.
    for (auto* table : result_tables_) table->setFixedHeight(std::min(390, 42 + table->rowCount() * 40));
    if (result_tables_.empty()) {
        sample_view_layout->addWidget(muted_label("No variant evidence rows were returned.", sample_results_view_));
    }
    render_variant_cards(variant_view_layout);

    apply_theme_colors();
    QString issue_text;
    for (const auto& error : last_batch_.errors) issue_text += QString::fromStdString(error) + '\n';
    status_->setToolTip(issue_text.trimmed());
    update_comparison_narrative();
}

std::vector<std::size_t> MainWindow::result_display_order() const {
    std::vector<std::size_t> order(last_batch_.results.size());
    for (std::size_t index = 0; index < order.size(); ++index) order[index] = index;
    std::sort(order.begin(), order.end(), [this](const std::size_t left, const std::size_t right) {
        const bool left_current = !current_bam_path_.isEmpty() && result_bam_paths_[static_cast<qsizetype>(left)] == current_bam_path_;
        const bool right_current = !current_bam_path_.isEmpty() && result_bam_paths_[static_cast<qsizetype>(right)] == current_bam_path_;
        if (left_current != right_current) return left_current;
        const auto left_bam = bam_label(result_bam_paths_[static_cast<qsizetype>(left)]).toCaseFolded();
        const auto right_bam = bam_label(result_bam_paths_[static_cast<qsizetype>(right)]).toCaseFolded();
        if (left_bam != right_bam) return left_bam < right_bam;
        const auto* left_evidence = std::get_if<VariantEvidence>(&last_batch_.results[left]);
        const auto* right_evidence = std::get_if<VariantEvidence>(&last_batch_.results[right]);
        if (left_evidence == nullptr || right_evidence == nullptr) return left < right;
        return display_query(left_evidence->query).toCaseFolded() < display_query(right_evidence->query).toCaseFolded();
    });
    return order;
}

void MainWindow::update_comparison_narrative() {
    // The text of other variant lists or settings must not be copied as that of these.
    if (const auto reason = outdated_reason(RunKind::variants); !reason.isEmpty()) {
        summary_text_->setPlainText(reason + " Click Calculate VAFs to update the summary.");
        copy_summary_button_->setEnabled(false);
        return;
    }
    std::vector<ComparativeEvidence> narrative_evidence;
    narrative_evidence.reserve(last_batch_.results.size());
    int suppressed = 0;
    QSet<QString> evaluated;                // "variant key\tBAM path"
    QSet<QString> looked_up_historically;   // Variant keys.
    for (const auto source_row : result_display_order()) {
        const auto* evidence = std::get_if<VariantEvidence>(&last_batch_.results[source_row]);
        if (evidence == nullptr) continue;
        if (is_no_call(evidence->query)) {
            ++suppressed;
            continue;
        }
        const auto& bam_path = result_bam_paths_[static_cast<qsizetype>(source_row)];
        const bool current_bam = !current_bam_path_.isEmpty() && bam_path == current_bam_path_;
        narrative_evidence.push_back({bam_label(bam_path).toStdString(), current_bam,
                                      result_variant_origins_[source_row], *evidence});
        const auto key = VisualizationPanel::variant_key(evidence->query);
        evaluated.insert(key + '\t' + bam_path);
        if (!current_bam) looked_up_historically.insert(key);
    }
    // Tell the narrative which lookups are missing, so that it does not draw
    // conclusions about every previous sample. It lists the variants whose
    // historical lookups were all skipped by the Settings minimum.
    for (const auto& item : result_variants_) {
        if (is_no_call(item.query)) continue;
        const auto key = VisualizationPanel::variant_key(item.query);
        // IGV may have added historical samples since the last calculation.
        // Include them as unevaluated until their results are available.
        for (const auto& bam_path : loaded_bam_paths_) {
            const auto pair = key + '\t' + bam_path;
            if (evaluated.contains(pair)) continue;
            const bool skipped = result_skips_.value(pair).startsWith("Skipped:") && !looked_up_historically.contains(key);
            VariantEvidence missing;
            missing.query = item.query;
            narrative_evidence.push_back({bam_label(bam_path).toStdString(),
                                          !current_bam_path_.isEmpty() && bam_path == current_bam_path_,
                                          item.origin, std::move(missing), false, skipped});
        }
    }
    const auto narrative = QString::fromStdString(comparison_narrative(narrative_evidence)).trimmed();
    summary_text_->setPlainText(narrative.isEmpty()
        ? QString("No comparison-specific narrative was generated. Variants listed in both sets are excluded, "
                  "and historical-only variants require a current BAM.")
            + (suppressed > 0 ? " Variants marked NOCALL are left out." : "")
        : narrative);
    copy_summary_button_->setEnabled(!narrative.isEmpty());
}

bool MainWindow::is_no_call(const VariantQuery& query) const {
    return no_call_keys_.contains(VisualizationPanel::variant_key(query));
}

void MainWindow::set_no_call(const VariantQuery& query, const bool no_call) {
    const auto key = VisualizationPanel::variant_key(query);
    if (no_call == no_call_keys_.contains(key)) return;
    if (no_call) no_call_keys_.insert(key);
    else no_call_keys_.remove(key);
    refresh_no_call_views();
    status_->setText((no_call ? "Marked NOCALL: " : "Restored: ") + display_query(query)
        + (no_call ? ". It is left out of the narrative, Phasing, Visualization, and External resources."
                   : ". It is back in the narrative, Phasing, Visualization, and External resources."));
}

void MainWindow::refresh_no_call_views() {
    std::erase_if(no_call_views_, [](const NoCallView& view) { return view.card.isNull() && view.button.isNull(); });
    for (const auto& view : no_call_views_) {
        const bool no_call = no_call_keys_.contains(view.key);
        if (view.card) view.card->set_no_call(no_call);
        if (view.button) {
            const QSignalBlocker blocker(view.button.data());
            view.button->setChecked(no_call);
        }
    }
    apply_theme_colors();
    // A running variant calculation rewrites the narrative when it finishes.
    // A BAM load may not, so busy() is too broad here.
    if (!(watcher_.isRunning() && run_kind_ == RunKind::variants)) update_comparison_narrative();
    refresh_phasing_variants();
    render_phasing();
    render_external_resources();
    update_viewer_state();
}

void MainWindow::copy_summary() {
    const auto summary = summary_text_->toPlainText().trimmed();
    if (summary.isEmpty()) return;
    QApplication::clipboard()->setText(summary);
    status_->setText("Summary copied to clipboard.");
}

void MainWindow::schedule_viewer_update() {
    if (viewer_update_timer_ != nullptr) viewer_update_timer_->start();
}

void MainWindow::update_viewer_state() {
    viewer_update_timer_->stop();
    if (visualization_ == nullptr) return;

    // Track order: the current BAM first, then the remaining BAMs as loaded.
    QStringList order;
    if (!current_bam_path_.isEmpty() && loaded_bam_paths_.contains(current_bam_path_)) order.append(current_bam_path_);
    for (const auto& path : loaded_bam_paths_) {
        if (path != current_bam_path_) order.append(path);
    }
    QList<ViewerBam> bams;
    for (const auto& path : order) {
        const auto loaded = loaded_bam_paths_.indexOf(path);
        const auto index = loaded >= 0 && loaded < loaded_index_paths_.size() ? loaded_index_paths_[loaded] : QString{};
        QString panel_error;
        if (loaded >= 0 && static_cast<std::size_t>(loaded) < loaded_engines_.size()) {
            const auto& engine = loaded_engines_[static_cast<std::size_t>(loaded)];
            if (const auto error = disease_panel_build_error(engine->sequences())) {
                panel_error = QString::fromStdString(*error);
            }
        }
        bams.append(ViewerBam{path, index, bam_label(path), path == current_bam_path_, panel_error});
    }

    using EvidenceSource = std::vector<std::pair<QString, const VariantEvidence*>>;
    EvidenceSource entered_evidence;
    for (std::size_t i = 0; i < last_batch_.results.size() && i < static_cast<std::size_t>(result_bam_paths_.size()); ++i) {
        if (const auto* evidence = std::get_if<VariantEvidence>(&last_batch_.results[i])) {
            entered_evidence.emplace_back(result_bam_paths_[static_cast<qsizetype>(i)], evidence);
        }
    }
    EvidenceSource panel_evidence;
    for (std::size_t i = 0; i < disease_panel_results_.size()
         && i < static_cast<std::size_t>(disease_panel_result_bam_paths_.size()); ++i) {
        panel_evidence.emplace_back(disease_panel_result_bam_paths_[static_cast<qsizetype>(i)], &disease_panel_results_[i]);
    }
    const auto make_variant = [&order](const VariantQuery& query, const QString& origin, const EvidenceSource& source) {
        ViewerVariant variant;
        variant.query = query;
        variant.origin = origin;
        variant.identifier = QString::fromStdString(external_variant_identifier(query));
        for (const auto& path : order) {
            const auto found = std::find_if(source.begin(), source.end(), [&](const auto& item) {
                return item.first == path && same_genomic_allele(item.second->query, query);
            });
            if (found == source.end()) continue;
            const auto& evidence = *found->second;
            const auto& count = evidence.counts;
            ViewerEvidence summary;
            summary.alternate = count.alternate_reads;
            summary.reference = count.reference_reads;
            summary.other = count.other_reads;
            summary.depth = count.informative_read_depth();
            summary.vaf = count.allele_fraction();
            summary.alternate_forward = count.alternate_forward_reads;
            summary.alternate_reverse = count.alternate_reverse_reads;
            summary.present = evidence_present(evidence);
            summary.molecules_available = evidence.molecule_counts_available;
            summary.alternate_molecules = count.alternate_molecules;
            summary.reference_molecules = count.reference_molecules;
            summary.molecule_vaf = count.molecule_allele_fraction();
            summary.caution = QString::fromStdString(evidence_caution(count));
            variant.evidence.insert(path, summary);
        }
        return variant;
    };

    QList<ViewerVariantSet> sets;
    ViewerVariantSet entered{"entered", "Entered variants", {}, 0, {}};
    const auto input = without_no_calls(classified_input(current_query_text_, historical_query_text_), no_call_keys_);
    entered.issues = static_cast<int>(input.issues);
    for (const auto& item : input.variants) {
        entered.variants.append(make_variant(item.query, item.origin == VariantOrigin::current ? "current"
            : item.origin == VariantOrigin::historical ? "historical" : "both", entered_evidence));
    }
    const QString older_settings = "The settings were changed after the last run. These VAFs use the earlier settings, and the "
                                   "histogram uses the new ones. Click %1 to update the VAFs.";
    if (settings_changed(RunKind::variants)) entered.note = older_settings.arg("Calculate VAFs");
    sets.append(entered);
    const auto& groups = disease_panel_groups();
    const auto panel_note = settings_changed(RunKind::disease_panel) ? older_settings.arg("Run disease panel") : QString();
    for (std::size_t group_index = 0; group_index < groups.size(); ++group_index) {
        ViewerVariantSet set{"panel:" + QString::number(group_index), QString::fromStdString(groups[group_index].disease),
                             QString::fromStdString(groups[group_index].note), 0, {}};
        if (!panel_note.isEmpty()) set.note = set.note.isEmpty() ? panel_note : panel_note + '\n' + set.note;
        for (const auto& query : groups[group_index].variants) set.variants.append(make_variant(query, "panel", panel_evidence));
        sets.append(set);
    }

    visualization_->set_bams(bams);
    visualization_->set_filters(filters());
    visualization_->set_variant_sets(sets, !last_batch_.results.empty() || !disease_panel_results_.empty());
}

void MainWindow::show_in_viewer(const VariantQuery& query, const QString& bam_path, const QString& set_hint) {
    update_viewer_state();
    tabs_->setCurrentIndex(visualization_tab_index_);
    visualization_->activate();
    visualization_->show_variant(query, set_hint, bam_path);
    status_->setText("Showing " + display_query(query) + " from " + bam_label(bam_path) + " in the Visualization tab.");
}

}  // namespace bamseek
