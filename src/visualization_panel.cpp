#include <bamseek/visualization_panel.hpp>

#include <QApplication>
#include <QButtonGroup>
#include <QClipboard>
#include <QComboBox>
#include <QDir>
#include <QFileDialog>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QLocale>
#include <QMenu>
#include <QMessageBox>
#include <QPointer>
#include <QPushButton>
#include <QRegularExpression>
#include <QScrollArea>
#include <QSettings>
#include <QShortcut>
#include <QSplitter>
#include <QStandardPaths>
#include <QTimer>
#include <QToolButton>
#include <QTreeWidget>
#include <QVBoxLayout>
#include <QtConcurrent>

#include <algorithm>
#include <cmath>
#include <unordered_map>

namespace bamseek {
namespace {

constexpr double variant_half_window = 20.0;

QString thousands(const qint64 value) { return QLocale(QLocale::English).toString(value); }

QString percent(const double fraction, const int digits = 1) {
    return QString::number(fraction * 100.0, 'f', digits) + '%';
}

QString upper(const std::string& text) { return QString::fromStdString(text).toUpper(); }

QString short_allele(const std::string& allele) {
    const auto text = QString::fromStdString(allele);
    return text.size() > 7 ? text.left(5) + QChar(0x2026) : text;
}

QString variant_title(const VariantQuery& query) {
    if (!query.gene.empty()) {
        QString title = QString::fromStdString(query.gene);
        if (!query.protein_change.empty()) title += ' ' + QString::fromStdString(query.protein_change);
        else if (!query.coding_change.empty()) title += ' ' + QString::fromStdString(query.coding_change);
        return title;
    }
    return QString::fromStdString(query.contig) + ':' + thousands(query.position + 1);
}

QString type_label(const std::string& type) {
    auto text = QString::fromStdString(type).toLower();
    if (text.isEmpty()) return {};
    if (text.contains("frameshift")) return "frameshift";
    if (text.contains("missense")) return "missense";
    if (text.contains("stop") || text.contains("nonsense")) return "stop";
    text.remove(QRegularExpression("_variant$"));
    return text.replace('_', ' ').left(14);
}

// Zero-based position reads are sorted at: the variant base, or the first
// deleted base of an anchored deletion.
std::int64_t sort_position(const VariantQuery& query) {
    if (query.reference.size() > query.alternate.size() && !query.alternate.empty()
        && query.reference.front() == query.alternate.front()) {
        return query.position + 1;
    }
    return query.position;
}

// A left-anchored insertion: REF is a prefix of a longer ALT.
bool is_insertion(const VariantQuery& query) {
    return !query.reference.empty() && query.alternate.size() > query.reference.size()
        && query.alternate.compare(0, query.reference.size(), query.reference) == 0;
}

// The VCF REF base at a zero-based position inside the variant, or 0.
char query_reference_at(const VariantQuery& query, const std::int64_t position) {
    const auto offset = position - query.position;
    if (offset < 0 || offset >= static_cast<std::int64_t>(query.reference.size())) return 0;
    return query.reference[static_cast<std::size_t>(offset)];
}

// Window that puts the base at a zero-based position in the exact center,
// with whole bases at both edges.
Locus centered_locus(const QString& contig, const std::int64_t position, const double half_window) {
    const double start = static_cast<double>(position) - half_window;
    return {contig, start, start + 2 * half_window + 1};
}

// Sorts reads at a variant: by insertion after the anchor for insertions,
// otherwise by the base (or deletion) at its sort position.
void sort_at_variant(TrackView* tracks, const VariantQuery& query) {
    if (is_insertion(query)) {
        const auto anchor = query.position + static_cast<std::int64_t>(query.reference.size()) - 1;
        tracks->sort_at(anchor, query_reference_at(query, anchor), true);
        return;
    }
    const auto position = sort_position(query);
    tracks->sort_at(position, query_reference_at(query, position));
}

QString safe_error(QString message, const ViewerBam& bam) {
    if (!bam.path.isEmpty()) message.replace(bam.path, bam.name);
    return message;
}

}  // namespace

struct VisualizationPanel::Worker {
    std::unordered_map<std::string, std::shared_ptr<EvidenceEngine>> engines;
    std::shared_ptr<ReferenceSequence> reference;
    std::string reference_uri;
};

QString VisualizationPanel::variant_key(const VariantQuery& submitted) {
    const auto query = trimmed_alleles(submitted);
    auto contig = upper(query.contig);
    if (contig.startsWith("CHR")) contig.remove(0, 3);
    if (contig == "M") contig = "MT";
    return contig + ':' + QString::number(query.position + 1) + ':' + upper(query.reference) + '>' + upper(query.alternate);
}

VisualizationPanel::VisualizationPanel(QWidget* parent) : QWidget(parent), worker_(std::make_shared<Worker>()) {
    pool_.setMaxThreadCount(1);
    build_ui();
    install_shortcuts();
}

VisualizationPanel::~VisualizationPanel() {
    pool_.clear();
    pool_.waitForDone();
}

void VisualizationPanel::build_ui() {
    auto* root = new QHBoxLayout(this);
    root->setContentsMargins(0, 8, 0, 0);
    auto* splitter = new QSplitter(Qt::Horizontal, this);
    root->addWidget(splitter);

    // Variant list.
    auto* sidebar = new QWidget(splitter);
    auto* side = new QVBoxLayout(sidebar);
    side->setContentsMargins(0, 0, 6, 0);
    side->setSpacing(6);
    set_selector_ = new QComboBox(sidebar);
    side->addWidget(set_selector_);
    list_header_ = new QLabel(sidebar);
    list_header_->setObjectName("MutedLabel");
    side->addWidget(list_header_);
    set_note_ = new QLabel(sidebar);
    set_note_->setObjectName("MutedLabel");
    set_note_->setWordWrap(true);
    set_note_->hide();
    side->addWidget(set_note_);
    variants_ = new QTreeWidget(sidebar);
    variants_->setColumnCount(3);
    variants_->setHeaderLabels({"Variant / BAM", "ALT/depth", "VAF"});
    variants_->setRootIsDecorated(false);
    variants_->setUniformRowHeights(false);
    variants_->setIndentation(10);
    variants_->setSelectionMode(QAbstractItemView::SingleSelection);
    variants_->header()->setStretchLastSection(false);
    variants_->header()->setSectionResizeMode(0, QHeaderView::Stretch);
    variants_->header()->setSectionResizeMode(1, QHeaderView::ResizeToContents);
    variants_->header()->setSectionResizeMode(2, QHeaderView::ResizeToContents);
    side->addWidget(variants_, 1);
    auto* copy_button = new QPushButton("Copy variants", sidebar);
    copy_button->setToolTip("Copy a one-line summary with read counts from the histogram BAM");
    side->addWidget(copy_button);
    sidebar->setMinimumWidth(240);

    // Tracks.
    auto* main = new QWidget(splitter);
    auto* layout = new QVBoxLayout(main);
    layout->setContentsMargins(6, 0, 0, 0);
    layout->setSpacing(6);
    auto* toolbar = new QHBoxLayout();
    toolbar->setSpacing(6);
    back_button_ = new QPushButton(QString(QChar(0x2190)), main);
    back_button_->setToolTip("Back (Alt+Left)");
    forward_button_ = new QPushButton(QString(QChar(0x2192)), main);
    forward_button_->setToolTip("Forward (Alt+Right)");
    for (auto* button : {back_button_, forward_button_}) {
        button->setObjectName("CompactButton");  // The usual padding would leave no room for the label.
        button->setFixedWidth(34);
        button->setEnabled(false);
        toolbar->addWidget(button);
    }
    locus_edit_ = new QLineEdit(main);
    locus_edit_->setPlaceholderText("chr9:5,073,770, chr9:5,073,700-5,073,840, or a gene");
    locus_edit_->setMinimumWidth(200);
    toolbar->addWidget(locus_edit_, 1);
    auto* zoom_out = new QPushButton(QString(QChar(0x2212)), main);
    zoom_out->setToolTip("Zoom out (-)");
    auto* zoom_in = new QPushButton("+", main);
    zoom_in->setToolTip("Zoom in (+)");
    for (auto* button : {zoom_out, zoom_in}) {
        button->setObjectName("CompactButton");
        button->setFixedWidth(34);
        toolbar->addWidget(button);
    }
    toolbar->addSpacing(8);
    squished_button_ = new QPushButton("Q · squished", main);
    expanded_button_ = new QPushButton("E · expanded", main);
    first_of_pair_button_ = new QPushButton("1st-of-pair strand", main);
    read_strand_button_ = new QPushButton("read strand", main);
    auto* display_group = new QButtonGroup(this);
    auto* color_group = new QButtonGroup(this);
    for (auto* button : {squished_button_, expanded_button_}) {
        button->setObjectName("ToolbarButton");
        button->setCheckable(true);
        display_group->addButton(button);
        toolbar->addWidget(button);
    }
    toolbar->addSpacing(4);
    for (auto* button : {first_of_pair_button_, read_strand_button_}) {
        button->setObjectName("ToolbarButton");
        button->setCheckable(true);
        color_group->addButton(button);
        toolbar->addWidget(button);
    }
    expanded_button_->setChecked(true);
    first_of_pair_button_->setChecked(true);
    first_of_pair_button_->setToolTip("Color reads by the strand of the first read in the pair (C toggles)");
    read_strand_button_->setToolTip("Color reads by their own strand (C toggles)");
    auto* sort_button = new QPushButton("S · sort", main);
    sort_button->setObjectName("ToolbarButton");
    sort_button->setToolTip("Sort reads by the base at the center (S)");
    toolbar->addWidget(sort_button);
    reference_button_ = new QToolButton(main);
    reference_button_->setPopupMode(QToolButton::InstantPopup);
    auto* reference_menu = new QMenu(reference_button_);
    reference_menu->addAction("Hosted hg19 (IGV, streamed)", this, [this] {
        QSettings().remove("visualization/reference_path");
        choose_reference();
    });
    reference_menu->addAction("Local FASTA or 2bit…", this, [this] {
        const auto path = QFileDialog::getOpenFileName(this, "Choose an hg19 reference", {},
            "Reference (*.fa *.fasta *.fna *.fa.gz *.fasta.gz *.2bit);;All files (*)");
        if (path.isEmpty()) return;
        QSettings().setValue("visualization/reference_path", path);
        choose_reference();
    });
    reference_button_->setMenu(reference_menu);
    toolbar->addWidget(reference_button_);
    auto* help_button = new QPushButton("?", main);
    help_button->setObjectName("CompactButton");
    help_button->setFixedWidth(30);
    help_button->setToolTip("Keyboard shortcuts (?)");
    toolbar->addWidget(help_button);
    layout->addLayout(toolbar);

    tracks_ = new TrackView(main);
    auto* scroll = new QScrollArea(main);
    scroll->setWidgetResizable(true);
    scroll->setFrameShape(QFrame::StyledPanel);
    scroll->setWidget(tracks_);
    layout->addWidget(scroll, 1);

    auto* histogram_header = new QHBoxLayout();
    histogram_header->addWidget(new QLabel("Histogram BAM", main));
    histogram_bam_selector_ = new QComboBox(main);
    histogram_bam_selector_->setMinimumWidth(220);
    histogram_header->addWidget(histogram_bam_selector_);
    auto* legend = new QLabel(
        "<span style='color:#16a34a'>■</span> A &nbsp;<span style='color:#2563eb'>■</span> C &nbsp;"
        "<span style='color:#b98300'>■</span> G &nbsp;<span style='color:#dc2626'>■</span> T &nbsp;"
        "<span style='color:#a21caf'>■</span> del &nbsp;<span style='color:#0891b2'>■</span> ins &nbsp;"
        "<span style='color:#6b7280'>■</span> N &nbsp; ┄ 2% · 5% &nbsp; ★ N&gt;5% &nbsp; reference base dimmed", main);
    legend->setObjectName("MutedLabel");
    histogram_header->addWidget(legend, 1);
    hover_label_ = new QLabel(main);
    hover_label_->setObjectName("MutedLabel");
    histogram_header->addWidget(hover_label_);
    layout->addLayout(histogram_header);
    histogram_ = new BaseHistogram(main);
    histogram_->setFixedHeight(170);
    layout->addWidget(histogram_);
    position_info_ = new QLabel(main);
    position_info_->setObjectName("MutedLabel");
    position_info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    layout->addWidget(position_info_);
    evidence_strip_ = new QLabel(main);
    evidence_strip_->setTextFormat(Qt::RichText);
    evidence_strip_->setWordWrap(true);
    layout->addWidget(evidence_strip_);

    splitter->addWidget(sidebar);
    splitter->addWidget(main);
    splitter->setStretchFactor(0, 0);
    splitter->setStretchFactor(1, 1);
    splitter->setSizes({300, 1100});

    toast_ = new QLabel(this);
    toast_->setStyleSheet("background: rgba(20,24,32,215); color: white; padding: 6px 12px; border-radius: 6px;");
    toast_->hide();
    toast_timer_ = new QTimer(this);
    toast_timer_->setSingleShot(true);
    connect(toast_timer_, &QTimer::timeout, toast_, &QLabel::hide);

    load_timer_ = new QTimer(this);
    load_timer_->setSingleShot(true);
    load_timer_->setInterval(120);
    connect(load_timer_, &QTimer::timeout, this, [this] {
        record_history();
        request_data();
    });

    connect(tracks_, &TrackView::locus_changed, this, [this](const bool final) {
        update_locus_text();
        histogram_->set_frame(tracks_->frame());
        if (final) load_timer_->start();
    });
    connect(tracks_, &TrackView::hovered, hover_label_, &QLabel::setText);
    connect(histogram_, &BaseHistogram::position_selected, position_info_, &QLabel::setText);
    connect(histogram_, &BaseHistogram::recenter, this, [this](const double position) {
        auto locus = tracks_->locus();
        const double span = locus.span();
        locus.start = position - span / 2.0;
        locus.end = position + span / 2.0;
        navigate(locus);
    });
    connect(locus_edit_, &QLineEdit::returnPressed, this, [this] { go_to_text(locus_edit_->text()); });
    connect(back_button_, &QPushButton::clicked, this, [this] { move_history(-1); });
    connect(forward_button_, &QPushButton::clicked, this, [this] { move_history(1); });
    connect(zoom_in, &QPushButton::clicked, this, [this] { tracks_->zoom(2.0); });
    connect(zoom_out, &QPushButton::clicked, this, [this] { tracks_->zoom(0.5); });
    connect(squished_button_, &QPushButton::clicked, this, [this] { tracks_->set_expanded(false); });
    connect(expanded_button_, &QPushButton::clicked, this, [this] { tracks_->set_expanded(true); });
    connect(first_of_pair_button_, &QPushButton::clicked, this, [this] { tracks_->set_color_by_first_of_pair(true); });
    connect(read_strand_button_, &QPushButton::clicked, this, [this] { tracks_->set_color_by_first_of_pair(false); });
    connect(sort_button, &QPushButton::clicked, this, [this] { sort_at_active(); });
    connect(help_button, &QPushButton::clicked, this, [this] { show_help(); });
    connect(copy_button, &QPushButton::clicked, this, [this] { copy_variants(); });
    connect(set_selector_, &QComboBox::currentIndexChanged, this, [this](const int index) {
        if (index < 0) return;
        change_set(set_selector_->itemData(index).toString());
        rebuild_variant_list();
    });
    connect(histogram_bam_selector_, &QComboBox::currentIndexChanged, this, [this](const int index) {
        if (index >= 0 && index != histogram_bam_) set_histogram_bam(index);
    });
    connect(variants_, &QTreeWidget::itemClicked, this, [this](QTreeWidgetItem* item) {
        if (item == nullptr) return;
        const auto key = item->data(0, Qt::UserRole).toString();
        const auto bam = item->data(0, Qt::UserRole + 1);
        if (bam.isValid()) set_histogram_bam(bam.toInt());
        if (key != active_key_) select_variant(key, true);
    });
    connect(variants_, &QTreeWidget::currentItemChanged, this, [this](QTreeWidgetItem* item) {
        if (item == nullptr) return;
        const auto key = item->data(0, Qt::UserRole).toString();
        if (!key.isEmpty() && key != active_key_) select_variant(key, true);
    });

    choose_reference();
    rebuild_set_selector();
    rebuild_variant_list();
}

void VisualizationPanel::install_shortcuts() {
    const auto add = [this](const QKeySequence& sequence, auto handler) {
        auto* shortcut = new QShortcut(sequence, this);
        shortcut->setContext(Qt::WidgetWithChildrenShortcut);
        connect(shortcut, &QShortcut::activated, this, handler);
    };
    add(QKeySequence(Qt::Key_Down), [this] { move_selection(1); });
    add(QKeySequence(Qt::Key_Up), [this] { move_selection(-1); });
    add(QKeySequence(Qt::Key_Q), [this] {
        squished_button_->setChecked(true);
        tracks_->set_expanded(false);
        toast("Q · squished");
    });
    add(QKeySequence(Qt::Key_E), [this] {
        expanded_button_->setChecked(true);
        tracks_->set_expanded(true);
        toast("E · expanded");
    });
    add(QKeySequence(Qt::Key_S), [this] { sort_at_active(); });
    add(QKeySequence(Qt::Key_C), [this] {
        const bool first = !tracks_->color_by_first_of_pair();
        tracks_->set_color_by_first_of_pair(first);
        (first ? first_of_pair_button_ : read_strand_button_)->setChecked(true);
        toast(first ? "C · first-of-pair strand" : "C · read strand");
    });
    add(QKeySequence(Qt::Key_B), [this] {
        if (bams_.size() < 2) return;
        set_histogram_bam((histogram_bam_ + 1) % static_cast<int>(bams_.size()));
        toast("B · histogram: " + bams_.value(histogram_bam_).name);
    });
    add(QKeySequence(Qt::Key_F), [this] {
        tracks_->set_reverse_strand(false);
        toast("F · positive strand");
    });
    add(QKeySequence(Qt::Key_R), [this] {
        tracks_->set_reverse_strand(!tracks_->reverse_strand());
        toast(tracks_->reverse_strand() ? "R · negative strand" : "R · positive strand");
    });
    add(QKeySequence(Qt::Key_T), [this] {
        tracks_->set_translation(!tracks_->translation());
        toast(tracks_->translation() ? "T · translation on" : "T · translation off");
    });
    add(QKeySequence(Qt::ALT | Qt::Key_Left), [this] { move_history(-1); });
    add(QKeySequence(Qt::ALT | Qt::Key_Right), [this] { move_history(1); });
    add(QKeySequence(Qt::Key_Plus), [this] { tracks_->zoom(2.0); });
    add(QKeySequence(Qt::Key_Equal), [this] { tracks_->zoom(2.0); });
    add(QKeySequence(Qt::Key_Minus), [this] { tracks_->zoom(0.5); });
    add(QKeySequence(Qt::Key_Question), [this] { show_help(); });
    add(QKeySequence(Qt::SHIFT | Qt::Key_Slash), [this] { show_help(); });
}

void VisualizationPanel::activate() {
    if (active_) return;
    active_ = true;
    load_genes();
    if (!tracks_->locus().valid() && !active_key_.isEmpty()) select_variant(active_key_, true);
    request_data();
}

void VisualizationPanel::set_bams(const QList<ViewerBam>& bams) {
    bool same = bams.size() == bams_.size();
    for (qsizetype i = 0; same && i < bams.size(); ++i) {
        same = bams[i].path == bams_[i].path && bams[i].index_path == bams_[i].index_path
            && bams[i].current == bams_[i].current && bams[i].panel_error == bams_[i].panel_error;
    }
    if (same) return;
    const auto previous_histogram = bams_.value(histogram_bam_).path;
    bams_ = bams;
    QStringList names;
    QList<bool> current;
    for (const auto& bam : bams_) {
        names.append(bam.name);
        current.append(bam.current);
    }
    tracks_->set_bams(names, current);
    loaded_.assign(static_cast<std::size_t>(bams_.size()), {});
    pending_.assign(static_cast<std::size_t>(bams_.size()), {});
    serials_.assign(static_cast<std::size_t>(bams_.size()), ++next_request_id_);
    views_.assign(static_cast<std::size_t>(bams_.size()), {});
    std::unordered_map<std::string, bool> keep;
    for (const auto& bam : bams_) keep[bam.path.toStdString()] = true;
    (void)QtConcurrent::run(&pool_, [worker = worker_, keep] {
        std::erase_if(worker->engines, [&keep](const auto& entry) { return !keep.contains(entry.first); });
    });

    histogram_bam_selector_->blockSignals(true);
    histogram_bam_selector_->clear();
    for (const auto& bam : bams_) histogram_bam_selector_->addItem(bam.name + (bam.current ? "  · current" : "  · historical"));
    histogram_bam_ = 0;
    for (qsizetype i = 0; i < bams_.size(); ++i) {
        if (bams_[i].path == previous_histogram) histogram_bam_ = static_cast<int>(i);
    }
    histogram_bam_selector_->setCurrentIndex(bams_.isEmpty() ? -1 : histogram_bam_);
    histogram_bam_selector_->blockSignals(false);
    rebuild_variant_list();
    update_histogram();
    request_data();
}

void VisualizationPanel::set_filters(const FilterSettings& filters) {
    filters_ = filters;
    request_data();
}

void VisualizationPanel::set_variant_sets(const QList<ViewerVariantSet>& sets, const bool calculated) {
    sets_ = sets;
    calculated_ = calculated;
    rebuild_set_selector();
    rebuild_variant_list();
    if (!initial_selection_done_) {
        const auto* set = current_set();
        if (set != nullptr && !set->variants.isEmpty()) {
            initial_selection_done_ = true;
            select_variant(variant_key(set->variants.front().query), active_);
        }
    }
    update_evidence_strip();
}

void VisualizationPanel::set_dark(const bool dark) {
    if (dark == dark_) return;
    dark_ = dark;
    rebuild_variant_list();
    update_evidence_strip();
}

void VisualizationPanel::show_variant(const VariantQuery& query, const QString& set_id, const QString& bam_path) {
    initial_selection_done_ = true;
    if (std::any_of(sets_.begin(), sets_.end(), [&](const auto& set) { return set.id == set_id; })) {
        change_set(set_id);
        rebuild_set_selector();
    }
    for (qsizetype i = 0; i < bams_.size(); ++i) {
        if (bams_[i].path == bam_path) set_histogram_bam(static_cast<int>(i));
    }
    rebuild_variant_list();
    active_key_.clear();
    select_variant(variant_key(query), true);
    // A variant outside the list still gets shown.
    if (active_variant() == nullptr) {
        navigate(centered_locus(QString::fromStdString(query.contig), sort_position(query), variant_half_window));
        sort_at_variant(tracks_, query);
    }
}

const ViewerVariantSet* VisualizationPanel::current_set() const {
    for (const auto& set : sets_) {
        if (set.id == current_set_id_) return &set;
    }
    return sets_.isEmpty() ? nullptr : &sets_.front();
}

const ViewerVariant* VisualizationPanel::active_variant() const {
    const auto* set = current_set();
    if (set == nullptr) return nullptr;
    for (const auto& variant : set->variants) {
        if (variant_key(variant.query) == active_key_) return &variant;
    }
    return nullptr;
}

void VisualizationPanel::change_set(const QString& id) {
    if (id == current_set_id_) return;
    const bool was_panel = current_set_id_.startsWith("panel:");
    current_set_id_ = id;
    position_info_->clear();
    if (was_panel != id.startsWith("panel:")) {
        // A custom query may already have loaded the same numerical locus.
        // Discard incompatible tracks and invalidate even queued completions.
        for (qsizetype i = 0; i < bams_.size(); ++i) {
            if (bams_[i].panel_error.isEmpty()) continue;
            serials_[i] = ++next_request_id_;
            loaded_[i] = {};
            pending_[i] = {};
            views_[i].reset();
            tracks_->set_bam_view(static_cast<int>(i), nullptr);
            if (!was_panel) tracks_->set_bam_message(static_cast<int>(i), bams_[i].panel_error);
        }
        request_data();
        update_histogram();
    }
    update_evidence_strip();
}

void VisualizationPanel::rebuild_set_selector() {
    set_selector_->blockSignals(true);
    set_selector_->clear();
    int selected = 0;
    for (qsizetype i = 0; i < sets_.size(); ++i) {
        const auto& set = sets_[i];
        set_selector_->addItem(QString("%1 (%2)").arg(set.label).arg(set.variants.size()), set.id);
        if (set.id == current_set_id_) selected = static_cast<int>(i);
    }
    set_selector_->setCurrentIndex(sets_.isEmpty() ? -1 : selected);
    if (!sets_.isEmpty()) change_set(sets_[selected].id);
    set_selector_->blockSignals(false);
}

void VisualizationPanel::rebuild_variant_list() {
    const auto* set = current_set();
    const QColor muted(dark_ ? "#98a4b9" : "#5b667a");
    const QColor present(dark_ ? "#88e1d4" : "#087568");
    variants_->blockSignals(true);
    variants_->clear();
    QTreeWidgetItem* active_item = nullptr;
    const int count = set == nullptr ? 0 : static_cast<int>(set->variants.size());
    QString header = QString("%1 variant%2").arg(count).arg(count == 1 ? "" : "s");
    if (bams_.isEmpty()) header += " · no BAMs";
    else if (!calculated_) header += QString(" · %1 BAM%2 · VAFs not calculated yet").arg(bams_.size()).arg(bams_.size() == 1 ? "" : "s");
    else header += QString(" · %1 BAM%2").arg(bams_.size()).arg(bams_.size() == 1 ? "" : "s");
    if (set != nullptr && set->issues > 0) header += QString(" · %1 line(s) not shown").arg(set->issues);
    list_header_->setText(header);
    set_note_->setVisible(set != nullptr && !set->note.isEmpty());
    if (set != nullptr) set_note_->setText(set->note);

    if (set != nullptr) {
        for (const auto& variant : set->variants) {
            const auto key = variant_key(variant.query);
            const auto& query = variant.query;
            QString title = variant_title(query) + "   " + QString::fromStdString(query.contig) + ':'
                + thousands(query.position + 1) + ' ' + short_allele(query.reference) + QChar(0x2192) + short_allele(query.alternate);
            QStringList chips;
            if (!type_label(query.variant_type).isEmpty()) chips << type_label(query.variant_type);
            if (!variant.origin.isEmpty()) chips << variant.origin;
            if (!chips.isEmpty()) title += "   [" + chips.join(" · ") + "]";
            auto* item = new QTreeWidgetItem(variants_);
            item->setText(0, title);
            item->setData(0, Qt::UserRole, key);
            item->setToolTip(0, variant.identifier + (query.coding_change.empty() ? QString() : "\n" + QString::fromStdString(query.coding_change)));
            item->setFirstColumnSpanned(true);
            auto font = item->font(0);
            font.setBold(true);
            item->setFont(0, font);
            for (qsizetype b = 0; b < bams_.size(); ++b) {
                const auto& bam = bams_[b];
                auto* child = new QTreeWidgetItem(item);
                child->setText(0, QString("%1 %2").arg(bam.current ? QChar(0x25CF) : QChar(0x25CB), bam.name));
                child->setData(0, Qt::UserRole, key);
                child->setData(0, Qt::UserRole + 1, static_cast<int>(b));
                const auto found = variant.evidence.constFind(bam.path);
                if (current_set_id_.startsWith("panel:") && !bam.panel_error.isEmpty()) {
                    child->setText(2, "Wrong build");
                    child->setToolTip(0, bam.panel_error);
                    child->setToolTip(2, bam.panel_error);
                } else if (found == variant.evidence.constEnd()) {
                    child->setText(1, QString(QChar(0x2014)));
                    child->setText(2, "not run");
                    child->setForeground(2, muted);
                } else {
                    const auto& e = *found;
                    child->setText(1, QString("%1/%2").arg(thousands(e.alternate), thousands(e.depth)));
                    child->setText(2, e.depth > 0 ? percent(e.vaf) : "N/A");
                    child->setForeground(2, e.present ? present : muted);
                    child->setToolTip(0, QString("%1 · REF %2 · ALT %3 · OTHER/N %4 · ALT F/R %5/%6%7")
                        .arg(bam.name).arg(e.reference).arg(e.alternate).arg(e.other).arg(e.alternate_forward)
                        .arg(e.alternate_reverse)
                        .arg(e.molecules_available
                                 ? QString(" · ALT molecules %1/%2 · molecule VAF %3").arg(e.alternate_molecules)
                                       .arg(e.alternate_molecules + e.reference_molecules)
                                       .arg(e.alternate_molecules + e.reference_molecules > 0 ? percent(e.molecule_vaf) : "N/A")
                                 : QString()));
                }
                if (b == histogram_bam_ && key == active_key_) {
                    auto child_font = child->font(0);
                    child_font.setBold(true);
                    child->setFont(0, child_font);
                }
            }
            if (key == active_key_) active_item = item;
        }
        variants_->expandAll();
    }
    if (count == 0) {
        auto* item = new QTreeWidgetItem(variants_);
        item->setText(0, current_set_id_ == "entered"
            ? "Enter variants in the VAF workspace (Current or Historical boxes)."
            : "This list has no variants.");
        item->setFlags(Qt::NoItemFlags);
        item->setFirstColumnSpanned(true);
    }
    if (active_item != nullptr) {
        variants_->setCurrentItem(active_item);
        variants_->scrollToItem(active_item);
    }
    variants_->blockSignals(false);
}

void VisualizationPanel::select_variant(const QString& key, const bool navigate_to) {
    active_key_ = key;
    rebuild_variant_list();
    update_evidence_strip();
    const auto* variant = active_variant();
    if (variant == nullptr || !navigate_to) return;
    navigate(centered_locus(QString::fromStdString(variant->query.contig), sort_position(variant->query), variant_half_window));
    sort_at_variant(tracks_, variant->query);
}

void VisualizationPanel::move_selection(const int step) {
    const auto* set = current_set();
    if (set == nullptr || set->variants.isEmpty()) return;
    int index = -1;
    for (qsizetype i = 0; i < set->variants.size(); ++i) {
        if (variant_key(set->variants[i].query) == active_key_) index = static_cast<int>(i);
    }
    const int next = index < 0 ? 0 : std::clamp(index + step, 0, static_cast<int>(set->variants.size()) - 1);
    const auto key = variant_key(set->variants[next].query);
    if (key != active_key_) select_variant(key, true);
}

void VisualizationPanel::navigate(const Locus& locus) {
    tracks_->set_locus(locus);
    update_locus_text();
    histogram_->set_frame(tracks_->frame());
    load_timer_->start();
}

void VisualizationPanel::go_to_text(const QString& text) {
    auto input = text.trimmed();
    input.remove(',');
    const QRegularExpression range(R"(^([A-Za-z0-9_.]+):(\d+)(?:-(\d+))?$)");
    const auto match = range.match(input);
    if (match.hasMatch()) {
        const auto contig = match.captured(1);
        const double first = match.captured(2).toDouble();
        if (match.captured(3).isEmpty()) {
            // A 1-based position: center its base.
            navigate(centered_locus(contig, static_cast<std::int64_t>(first) - 1, variant_half_window));
        } else {
            const double last = match.captured(3).toDouble();
            if (last < first) {
                toast("The end of the range is before its start.");
                return;
            }
            navigate({contig, first - 1, last});
        }
        tracks_->setFocus();
        return;
    }
    if (genes_) {
        if (const auto gene = genes_->find(input.toStdString())) {
            const double padding = std::max(50.0, (gene->end - gene->start) * 0.05);
            navigate({QString::fromStdString(gene->contig), gene->start - padding, gene->end + padding});
            tracks_->setFocus();
            return;
        }
        toast("No gene or locus matches “" + text.trimmed() + "”.");
        return;
    }
    toast(genes_loading_ ? "Genes are still loading; enter a locus such as chr9:5,073,770."
                         : "Enter a locus such as chr9:5,073,770 or chr9:5,073,700-5,073,840.");
}

void VisualizationPanel::record_history() {
    if (moving_history_) {
        moving_history_ = false;
        return;
    }
    const auto& locus = tracks_->locus();
    if (!locus.valid()) return;
    if (history_index_ >= 0) {
        const auto& last = history_[static_cast<std::size_t>(history_index_)];
        if (last.contig == locus.contig && std::abs(last.start - locus.start) < 0.5 && std::abs(last.end - locus.end) < 0.5) return;
    }
    history_.resize(static_cast<std::size_t>(history_index_ + 1));
    history_.push_back(locus);
    if (history_.size() > 200) history_.erase(history_.begin());
    history_index_ = static_cast<int>(history_.size()) - 1;
    back_button_->setEnabled(history_index_ > 0);
    forward_button_->setEnabled(false);
}

void VisualizationPanel::move_history(const int step) {
    const int target = history_index_ + step;
    if (target < 0 || target >= static_cast<int>(history_.size())) return;
    history_index_ = target;
    moving_history_ = true;
    navigate(history_[static_cast<std::size_t>(target)]);
    back_button_->setEnabled(history_index_ > 0);
    forward_button_->setEnabled(history_index_ + 1 < static_cast<int>(history_.size()));
}

void VisualizationPanel::update_locus_text() {
    const auto& locus = tracks_->locus();
    if (!locus.valid() || locus_edit_->hasFocus()) return;
    const auto start = static_cast<qint64>(std::floor(locus.start)) + 1;
    const auto end = static_cast<qint64>(std::ceil(locus.end));
    locus_edit_->setText(QString("%1:%2-%3").arg(locus.contig, thousands(start), thousands(end)));
}

QString VisualizationPanel::filters_key() const {
    return QString("%1/%2/%3%4%5").arg(filters_.minimum_mapping_quality).arg(filters_.minimum_base_quality)
        .arg(filters_.include_duplicates).arg(filters_.include_secondary).arg(filters_.include_supplementary);
}

QString VisualizationPanel::reference_uri() const {
    const auto local = QSettings().value("visualization/reference_path").toString();
    return local.isEmpty() ? QString(hosted_hg19_reference_uri) : local;
}

void VisualizationPanel::choose_reference() {
    const auto local = QSettings().value("visualization/reference_path").toString();
    reference_button_->setText(local.isEmpty() ? "Reference: hosted hg19" : "Reference: " + QFileInfo(local).fileName());
    reference_button_->setToolTip(local.isEmpty()
        ? "Reference bases stream by byte range from IGV's hosted hg19 FASTA. Choose a local FASTA (.fai indexed) or 2bit to work offline."
        : local);
    reference_loaded_ = {};
    reference_pending_ = {};
    ++reference_serial_;
    request_data();
}

bool VisualizationPanel::covers_locus(const LoadedRange& range, const QString& filters, const QString& source) const {
    const auto& locus = tracks_->locus();
    return locus.valid() && range.covers(locus.contig, static_cast<std::int64_t>(std::floor(locus.start)),
                                         static_cast<std::int64_t>(std::ceil(locus.end)), filters, source);
}

void VisualizationPanel::request_data() {
    if (!active_) return;
    const auto locus = tracks_->locus();
    histogram_->set_frame(tracks_->frame());
    if (!locus.valid()) {
        update_histogram();
        return;
    }
    if (locus.span() > visibility_window_bases) {
        update_histogram();
        return;
    }
    const auto view_start = static_cast<std::int64_t>(std::floor(locus.start));
    const auto view_end = static_cast<std::int64_t>(std::ceil(locus.end));
    const auto span = view_end - view_start;
    const auto load_start = std::max<std::int64_t>(0, view_start - span);
    const auto load_end = view_end + span;
    const auto filters_now = filters_key();
    const auto source = reference_uri();

    if (!reference_loaded_.covers(locus.contig, view_start, view_end, {}, source)
        && !reference_pending_.covers(locus.contig, view_start, view_end, {}, source)) {
        load_reference(locus.contig, load_start, load_end);
    }

    for (std::size_t i = 0; i < static_cast<std::size_t>(bams_.size()); ++i) {
        const auto& panel_error = bams_[static_cast<qsizetype>(i)].panel_error;
        if (current_set_id_.startsWith("panel:") && !panel_error.isEmpty()) {
            tracks_->set_bam_message(static_cast<int>(i), panel_error);
            continue;
        }
        if (loaded_[i].covers(locus.contig, view_start, view_end, filters_now, {})) {
            tracks_->set_bam_view(static_cast<int>(i), views_[i]);
            continue;
        }
        if (pending_[i].covers(locus.contig, view_start, view_end, filters_now, {})) {
            continue;
        }
        tracks_->set_bam_view(static_cast<int>(i), nullptr);
        const LoadedRange requested{locus.contig, load_start, load_end, filters_now, {}};
        pending_[i] = requested;
        const auto serial = serials_[i] = ++next_request_id_;
        const auto bam = bams_[static_cast<qsizetype>(i)];
        const auto filters = filters_;
        const auto contig = locus.contig.toStdString();
        QPointer<VisualizationPanel> self(this);
        (void)QtConcurrent::run(&pool_, [self, worker = worker_, bam, filters, contig, load_start, load_end, serial, i, requested] {
            std::shared_ptr<const AlignmentView> view;
            std::optional<std::int64_t> contig_length;
            QString error;
            try {
                auto& engine = worker->engines[bam.path.toStdString()];
                if (!engine) {
                    igv::Resource resource{.uri = bam.path.toStdString()};
                    if (!bam.index_path.isEmpty()) resource.index_uri = bam.index_path.toStdString();
                    engine = std::make_shared<EvidenceEngine>(std::move(resource));
                }
                const auto name = resolve_contig_name(engine->sequences(), contig);
                if (!name) throw std::invalid_argument("This BAM has no contig named " + contig + ".");
                for (const auto& sequence : engine->sequences()) {
                    if (sequence.name == *name) contig_length = sequence.length;
                }
                if (contig_length && load_start >= *contig_length) {
                    throw std::invalid_argument("This position is beyond the end of " + contig + ".");
                }
                view = std::make_shared<AlignmentView>(engine->alignment_view(contig, load_start, load_end, filters));
            } catch (const std::exception& exception) {
                error = safe_error(QString::fromStdString(exception.what()), bam);
            }
            QMetaObject::invokeMethod(qApp, [self, view, contig_length, error, serial, i, bam, requested] {
                if (!self || i >= self->serials_.size() || self->serials_[i] != serial
                    || self->bams_[static_cast<qsizetype>(i)].path != bam.path
                    || self->bams_[static_cast<qsizetype>(i)].index_path != bam.index_path) return;
                if (self->covers_locus(self->loaded_[i], self->filters_key(), {})) {
                    // The user came back to reads that are already loaded. Keep them.
                    self->pending_[i] = {};
                    return;
                }
                self->loaded_[i] = view ? requested : LoadedRange{};
                self->pending_[i] = {};
                self->views_[i] = view;
                // Navigation may precede the next debounced request. Retain
                // this result as a cache entry, but never draw it at another contig.
                if (self->tracks_->locus().contig != requested.contig) return;
                if (!error.isEmpty()) {
                    self->tracks_->set_bam_view(static_cast<int>(i), nullptr);
                    self->tracks_->set_bam_message(static_cast<int>(i), "Could not read this BAM here: " + error);
                } else {
                    self->tracks_->set_bam_view(static_cast<int>(i), view);
                    if (contig_length) self->tracks_->set_contig_length(contig_length);
                }
                if (static_cast<int>(i) == self->histogram_bam_) self->update_histogram();
            }, Qt::QueuedConnection);
        });
        tracks_->set_bam_message(static_cast<int>(i), {});
    }
    update_histogram();
}

void VisualizationPanel::load_reference(const QString& contig, const std::int64_t start, const std::int64_t end) {
    const auto source = reference_uri();
    reference_pending_ = {contig, start, end, {}, source};
    const int serial = ++reference_serial_;
    QPointer<VisualizationPanel> self(this);
    (void)QtConcurrent::run(&pool_, [self, worker = worker_, source, contig, start, end, serial] {
        std::string bases;
        QString error;
        try {
            if (!worker->reference || worker->reference_uri != source.toStdString()) {
                worker->reference.reset();
                worker->reference = std::make_shared<ReferenceSequence>(source.toStdString());
                worker->reference_uri = source.toStdString();
            }
            bases = worker->reference->bases(contig.toStdString(), start, end);
        } catch (const std::exception& exception) {
            error = QString::fromStdString(exception.what());
        }
        QMetaObject::invokeMethod(qApp, [self, contig, start, bases = std::move(bases), error, serial]() mutable {
            if (!self || serial != self->reference_serial_) return;
            if (self->covers_locus(self->reference_loaded_, {}, self->reference_uri())) {
                self->reference_pending_ = {};
                return;
            }
            self->reference_loaded_ = self->reference_pending_;
            self->reference_pending_ = {};
            if (!error.isEmpty()) {
                self->tracks_->set_reference_message("Reference unavailable: " + error);
            } else {
                self->tracks_->set_reference(contig, start, std::move(bases));
            }
            self->update_histogram();
        }, Qt::QueuedConnection);
    });
}

void VisualizationPanel::load_genes() {
    if (genes_ || genes_loading_) return;
    genes_loading_ = true;
    const auto cache_directory = QStandardPaths::writableLocation(QStandardPaths::CacheLocation);
    QDir().mkpath(cache_directory);
    const auto cache = cache_directory + "/hg19.ncbiRefSeqCurated.genePred";
    QPointer<VisualizationPanel> self(this);
    (void)QtConcurrent::run([self, cache] {
        std::shared_ptr<const GeneAnnotations> genes;
        QString error;
        try {
            if (QFileInfo(cache).size() > 0) {
                genes = std::make_shared<const GeneAnnotations>(GeneAnnotations::load(cache.toStdString()));
            }
        } catch (const std::exception&) {
            genes.reset();
        }
        if (!genes) {
            try {
                genes = std::make_shared<const GeneAnnotations>(
                    GeneAnnotations::load(hosted_hg19_genes_uri, cache.toStdString()));
            } catch (const std::exception& exception) {
                error = QString::fromStdString(exception.what());
            }
        }
        QMetaObject::invokeMethod(qApp, [self, genes, error] {
            if (!self) return;
            self->genes_loading_ = false;
            if (genes) {
                self->genes_ = genes;
                self->tracks_->set_genes(genes, "RefSeq Curated");
            } else {
                self->tracks_->set_genes_message("Genes unavailable: " + error);
            }
        }, Qt::QueuedConnection);
    });
}

void VisualizationPanel::set_histogram_bam(const int bam) {
    if (bam < 0 || bam >= bams_.size()) return;
    histogram_bam_ = bam;
    histogram_bam_selector_->blockSignals(true);
    histogram_bam_selector_->setCurrentIndex(bam);
    histogram_bam_selector_->blockSignals(false);
    position_info_->clear();
    rebuild_variant_list();
    update_histogram();
    update_evidence_strip();
}

void VisualizationPanel::update_histogram() {
    histogram_->set_frame(tracks_->frame());
    if (bams_.isEmpty()) {
        histogram_->set_counts(nullptr, tracks_);
        histogram_->set_message("Add BAMs in the VAF workspace to see per-base allele fractions.");
        return;
    }
    if (current_set_id_.startsWith("panel:") && !bams_[histogram_bam_].panel_error.isEmpty()) {
        histogram_->set_counts(nullptr, tracks_);
        histogram_->set_message(bams_[histogram_bam_].panel_error);
        return;
    }
    const auto index = static_cast<std::size_t>(histogram_bam_);
    const auto view = index < views_.size() ? views_[index] : nullptr;
    const auto& locus = tracks_->locus();
    if (view && locus.valid() && view->contig.size() > 0) {
        const auto start = static_cast<std::int64_t>(std::floor(locus.start));
        const auto end = static_cast<std::int64_t>(std::ceil(locus.end));
        if (view->filtered.end > start && loaded_[index].covers(locus.contig, start,
                std::min<std::int64_t>(end, view->filtered.end), filters_key(), {})) {
            histogram_->set_counts(view, tracks_);
            return;
        }
    }
    histogram_->set_counts(nullptr, tracks_);
}

void VisualizationPanel::update_evidence_strip() {
    const auto* variant = active_variant();
    if (variant == nullptr || bams_.isEmpty()) {
        evidence_strip_->clear();
        return;
    }
    const auto& bam = bams_.value(histogram_bam_);
    QString html = QString("<b>%1</b> · %2 &nbsp;&nbsp;").arg(variant_title(variant->query).toHtmlEscaped(), bam.name.toHtmlEscaped());
    const auto found = variant->evidence.constFind(bam.path);
    if (current_set_id_.startsWith("panel:") && !bam.panel_error.isEmpty()) {
        html += bam.panel_error.toHtmlEscaped();
    } else if (found == variant->evidence.constEnd()) {
        html += QString("<span style='color:%1'>VAF not calculated for this BAM. Click Calculate VAFs in the VAF workspace.</span>")
            .arg(dark_ ? "#98a4b9" : "#5b667a");
    } else {
        const auto& e = *found;
        html += QString("REF <b>%1</b> &nbsp; ALT <b>%2</b> &nbsp; OTHER/N <b>%3</b> &nbsp; ALT F/R %4/%5 &nbsp; "
                        "<b>read VAF %6</b>")
            .arg(thousands(e.reference), thousands(e.alternate), thousands(e.other))
            .arg(e.alternate_forward).arg(e.alternate_reverse).arg(e.depth > 0 ? percent(e.vaf, 2) : "N/A");
        if (e.molecules_available) {
            html += QString(" &nbsp; molecules %1/%2 · %3").arg(thousands(e.alternate_molecules),
                thousands(e.alternate_molecules + e.reference_molecules),
                e.alternate_molecules + e.reference_molecules > 0 ? percent(e.molecule_vaf, 2) : "N/A");
        }
        if (!e.caution.isEmpty()) {
            html += QString(" &nbsp; <span style='color:%1'><b>").arg(dark_ ? "#ffd18a" : "#9a5b05") + e.caution.toHtmlEscaped() + "</b></span>";
        }
    }
    evidence_strip_->setText(html);
}

void VisualizationPanel::sort_at_active() {
    const auto* variant = active_variant();
    const auto& locus = tracks_->locus();
    if (!locus.valid()) return;
    std::int64_t position = static_cast<std::int64_t>(std::floor(locus.center()));
    if (variant != nullptr && variant_key(variant->query).section(':', 0, 0)
            == QString(locus.contig).toUpper().remove(QRegularExpression("^CHR"))) {
        const auto variant_position = sort_position(variant->query);
        if (variant_position >= locus.start && variant_position < locus.end) {
            sort_at_variant(tracks_, variant->query);
            toast(is_insertion(variant->query) ? "S · sorted by insertion at " + thousands(variant->query.position + 1)
                                               : "S · sorted at " + thousands(variant_position + 1));
            return;
        }
    }
    tracks_->sort_at(position);
    toast("S · sorted at " + thousands(position + 1));
}

void VisualizationPanel::copy_variants() {
    const auto* set = current_set();
    if (set == nullptr || set->variants.isEmpty()) return;
    const auto& bam = bams_.value(histogram_bam_);
    QStringList parts;
    for (const auto& variant : set->variants) {
        const auto found = variant.evidence.constFind(bam.path);
        parts << (found == variant.evidence.constEnd() || bam.path.isEmpty()
            ? variant_title(variant.query)
            : QString("%1 (%2/%3 reads)").arg(variant_title(variant.query)).arg(found->alternate).arg(found->depth));
    }
    QApplication::clipboard()->setText(parts.join(", "));
    toast(bam.path.isEmpty() ? "Copied variant list" : "Copied with read counts from " + bam.name);
}

void VisualizationPanel::show_help() {
    QMessageBox::information(this, "Visualization shortcuts",
        "<table cellpadding='3'>"
        "<tr><td><b>↑ ↓</b></td><td>Previous / next variant</td></tr>"
        "<tr><td><b>Q / E</b></td><td>Squished / expanded rows</td></tr>"
        "<tr><td><b>S</b></td><td>Sort reads by the base at the variant (or center)</td></tr>"
        "<tr><td><b>C</b></td><td>Color by first-of-pair strand ↔ read strand</td></tr>"
        "<tr><td><b>B</b></td><td>Next BAM for the base histogram</td></tr>"
        "<tr><td><b>F / R</b></td><td>Sequence: positive strand / toggle strand</td></tr>"
        "<tr><td><b>T</b></td><td>Three-frame translation</td></tr>"
        "<tr><td><b>+ / −</b></td><td>Zoom in / out (also ⌘/Ctrl+scroll or pinch)</td></tr>"
        "<tr><td><b>Alt+← / →</b></td><td>Locus history back / forward</td></tr>"
        "</table>"
        "<p>Drag or scroll sideways to pan; scroll over a BAM to move through its reads; double-click to zoom in. "
        "Click a read or the coverage track for details. In the histogram, click a bar for counts, double-click to "
        "center on it, and drag the dotted split line to rescale the 0–10% band.</p>");
}

void VisualizationPanel::toast(const QString& text) {
    toast_->setText(text);
    toast_->adjustSize();
    toast_->move((width() - toast_->width()) / 2, height() - toast_->height() - 24);
    toast_->raise();
    toast_->show();
    toast_timer_->start(1400);
}

}  // namespace bamseek
