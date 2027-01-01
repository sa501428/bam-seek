#include <bamseek/variant_cards.hpp>

#include <QFontMetrics>
#include <QFrame>
#include <QGraphicsOpacityEffect>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QLocale>
#include <QPainter>
#include <QPushButton>
#include <QSignalBlocker>
#include <QStyle>
#include <QVBoxLayout>

#include <algorithm>

namespace bamseek {
namespace {

constexpr double low_band = 0.4;  // Share of the bar width given to 0–10%.

QString thousands(const int value) { return QLocale(QLocale::English).toString(value); }

QString percent(const double fraction) {
    const double value = fraction * 100.0;
    return QString::number(value, 'f', value > 0 && value < 1 ? 2 : 1) + '%';
}

QLabel* label(const QString& text, QWidget* parent, const char* object_name = nullptr) {
    auto* result = new QLabel(text, parent);
    if (object_name != nullptr) result->setObjectName(object_name);
    return result;
}

QLabel* value_label(const QString& text, QWidget* parent, const bool strong = false) {
    auto* result = new QLabel(text, parent);
    result->setAlignment(Qt::AlignRight | Qt::AlignVCenter);
    if (strong) {
        auto font = result->font();
        font.setBold(true);
        result->setFont(font);
    }
    return result;
}

}  // namespace

VafBar::VafBar(QWidget* parent) : QWidget(parent) {
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
    setToolTip("Bar scale: the first 40% spans 0–10% VAF (tick at 10%); the rest spans 10–100%.");
}

void VafBar::set_value(const std::optional<double> fraction) {
    fraction_ = fraction;
    update();
}

void VafBar::set_current(const bool current) {
    current_ = current;
    update();
}

void VafBar::set_dark(const bool dark) {
    dark_ = dark;
    update();
}

double VafBar::offset(const double fraction, const double width) {
    const double value = std::clamp(fraction, 0.0, 1.0);
    if (value <= 0.1) return width * low_band * value / 0.1;
    return width * (low_band + (1.0 - low_band) * (value - 0.1) / 0.9);
}

void VafBar::paintEvent(QPaintEvent*) {
    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing);
    const QRectF track(0.5, (height() - 8) / 2.0, width() - 1.0, 8);
    painter.setPen(Qt::NoPen);
    painter.setBrush(QColor(dark_ ? "#2f384a" : "#d9dee8"));
    painter.drawRoundedRect(track, 4, 4);
    if (!fraction_) {
        painter.setPen(QPen(QColor(dark_ ? "#8a96ab" : "#717c90"), 1, Qt::DashLine));
        painter.drawLine(QPointF(track.left() + 4, track.center().y()), QPointF(track.right() - 4, track.center().y()));
        return;
    }
    const QColor fill = current_ ? QColor(dark_ ? "#b8adff" : "#5b48d6") : QColor(dark_ ? "#7fd6c9" : "#0a8273");
    const double w = offset(*fraction_, track.width());
    if (*fraction_ > 0) {
        painter.setBrush(fill);
        painter.drawRoundedRect(QRectF(track.left(), track.top(), std::max(3.0, w), track.height()), 4, 4);
    }
    // 10% split tick.
    painter.setPen(QPen(QColor(dark_ ? "#a3aec2" : "#66718a"), 1));
    const double tick = track.left() + offset(0.1, track.width());
    painter.drawLine(QPointF(tick, track.top() - 2), QPointF(tick, track.bottom() + 2));
}

VariantCard::VariantCard(const VariantCardData& data, const bool dark, QWidget* parent) : QFrame(parent) {
    setObjectName("SampleCard");
    auto* layout = new QVBoxLayout(this);
    layout->setContentsMargins(14, 10, 14, 12);
    layout->setSpacing(8);

    auto* header = new QHBoxLayout();
    header->setSpacing(8);
    auto* title = label(data.title, this, "SampleName");
    title->setTextInteractionFlags(Qt::TextSelectableByMouse);
    header->addWidget(title);
    auto* coordinates = label(data.coordinates, this, "MutedLabel");
    coordinates->setTextInteractionFlags(Qt::TextSelectableByMouse);
    if (!data.coordinates_tooltip.isEmpty()) coordinates->setToolTip(data.coordinates_tooltip);
    header->addWidget(coordinates);
    if (!data.variant_type.isEmpty()) header->addWidget(label(data.variant_type, this, "Pill"));
    if (!data.badge.isEmpty()) {
        header->addWidget(label(data.badge, this, "CategoryBoth"));
    } else {
        header->addWidget(label(data.origin == VariantOrigin::current ? "Current only"
                                    : data.origin == VariantOrigin::historical ? "Historical only" : "Both",
                                this, data.origin == VariantOrigin::current ? "CategoryCurrent"
                                    : data.origin == VariantOrigin::historical ? "CategoryHistorical" : "CategoryBoth"));
    }
    header->addStretch(1);
    auto* copy_button = new QPushButton("Copy identifier", this);
    copy_button->setToolTip("Copy only the structured genomic variant identifier");
    auto* external_button = new QPushButton("External resources", this);
    external_button->setToolTip("Select this variant in the External resources tab");
    header->addWidget(copy_button);
    header->addWidget(external_button);
    if (data.copy_identifier) connect(copy_button, &QPushButton::clicked, this, data.copy_identifier);
    if (data.open_external) connect(external_button, &QPushButton::clicked, this, data.open_external);
    if (data.toggle_no_call) {
        no_call_button_ = new QPushButton("NOCALL", this);
        no_call_button_->setObjectName("NoCallButton");
        no_call_button_->setCheckable(true);
        no_call_button_->setToolTip("Suppress this variant: leave it out of the comparison narrative and the Phasing, "
                                    "Visualization, and External resources tabs. Click again to restore it.");
        header->addWidget(no_call_button_);
        connect(no_call_button_, &QPushButton::toggled, this, data.toggle_no_call);
    }
    layout->addLayout(header);

    body_ = new QWidget(this);
    layout->addWidget(body_);
    auto* grid = new QGridLayout(body_);
    grid->setContentsMargins(0, 0, 0, 0);
    grid->setHorizontalSpacing(12);
    grid->setVerticalSpacing(6);
    const QStringList headings{"Sample", "Reads ALT/depth", "Read VAF", "", "Mol. ALT/depth", "Molecule VAF", "",
                               "ALT F/R", ""};
    for (int column = 0; column < headings.size(); ++column) {
        auto* heading = label(headings[column], body_, "MutedLabel");
        if (column == 1 || column == 2 || column == 4 || column == 5 || column == 7) heading->setAlignment(Qt::AlignRight | Qt::AlignVCenter);
        grid->addWidget(heading, 0, column);
    }
    // Fixed widths keep the columns aligned from one card to the next.
    grid->setColumnMinimumWidth(0, 230);
    grid->setColumnMinimumWidth(1, 110);
    grid->setColumnMinimumWidth(2, 62);
    grid->setColumnMinimumWidth(4, 106);
    grid->setColumnMinimumWidth(5, 88);
    grid->setColumnMinimumWidth(7, 64);
    grid->setColumnMinimumWidth(8, 86);
    grid->setColumnStretch(0, 1);
    grid->setColumnStretch(3, 2);
    grid->setColumnStretch(6, 2);

    rows_.resize(data.samples.size());
    for (std::size_t index = 0; index < data.samples.size(); ++index) {
        const int grid_row = 2 * static_cast<int>(index) + 1;
        const auto& sample = data.samples[index];
        auto& row = rows_[index];
        auto* name_box = new QWidget(body_);
        auto* name_layout = new QHBoxLayout(name_box);
        name_layout->setContentsMargins(0, 0, 0, 0);
        name_layout->setSpacing(6);
        auto* role = label(sample.current ? "Current" : "Historical", name_box, sample.current ? "CurrentRole" : "HistoricalRole");
        role->setSizePolicy(QSizePolicy::Fixed, QSizePolicy::Preferred);
        name_layout->addWidget(role);
        row.name = new QLabel(name_box);
        row.name->setMinimumWidth(60);
        row.name->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
        row.name->setText(QFontMetrics(row.name->font()).elidedText(sample.bam_name, Qt::ElideMiddle, 132));
        name_layout->addWidget(row.name, 1);
        grid->addWidget(name_box, grid_row, 0);

        row.reads = value_label({}, body_);
        row.read_vaf = value_label({}, body_);
        row.read_bar = new VafBar(body_);
        row.molecules = value_label({}, body_);
        row.molecule_vaf = value_label({}, body_);
        row.molecule_bar = new VafBar(body_);
        row.strands = value_label({}, body_);
        row.note = label({}, body_, "MutedLabel");
        row.note->setWordWrap(true);  // Or its width would squeeze the other columns.
        row.igv = new QPushButton("Open IGV", body_);
        row.igv->setObjectName("IgvButton");
        row.igv->setToolTip("Show this variant in the Visualization tab, focused on this BAM");
        for (auto* bar : {row.read_bar, row.molecule_bar}) {
            bar->set_current(sample.current);
            bar->set_dark(dark);
        }
        grid->addWidget(row.reads, grid_row, 1);
        grid->addWidget(row.read_vaf, grid_row, 2);
        grid->addWidget(row.read_bar, grid_row, 3);
        grid->addWidget(row.molecules, grid_row, 4);
        grid->addWidget(row.molecule_vaf, grid_row, 5);
        grid->addWidget(row.molecule_bar, grid_row, 6);
        grid->addWidget(row.strands, grid_row, 7);
        grid->addWidget(row.note, grid_row, 1, 1, 7);
        row.caution = label({}, body_, "CautionLabel");
        row.caution->setWordWrap(true);
        grid->addWidget(row.caution, grid_row + 1, 0, 1, 9);
        grid->addWidget(row.igv, grid_row, 8);
        connect(row.igv, &QPushButton::clicked, this, [this, index] {
            if (rows_[index].sample.open_igv) rows_[index].sample.open_igv();
        });
        set_sample(static_cast<int>(index), sample);
    }
    set_no_call(data.no_call);
}

void VariantCard::set_no_call(const bool no_call) {
    if (no_call_button_ != nullptr) {
        const QSignalBlocker blocker(no_call_button_);
        no_call_button_->setChecked(no_call);
    }
    if (no_call) {
        auto* fade = new QGraphicsOpacityEffect(body_);
        fade->setOpacity(0.75);
        body_->setGraphicsEffect(fade);  // Replaces, and deletes, any earlier effect.
    } else {
        body_->setGraphicsEffect(nullptr);
    }
}

bool VariantCard::waiting(const int row) const {
    return row >= 0 && row < rows() && rows_[static_cast<std::size_t>(row)].sample.state == SampleState::waiting;
}

int VariantCard::waiting_rows() const {
    return static_cast<int>(std::count_if(rows_.begin(), rows_.end(), [](const Row& row) {
        return row.sample.state == SampleState::waiting;
    }));
}

void VariantCard::set_sample(const int index, VariantCardSample sample) {
    if (index < 0 || index >= rows()) return;
    auto& row = rows_[static_cast<std::size_t>(index)];
    row.sample = std::move(sample);
    const auto& value = row.sample;
    const bool evaluated = value.state == SampleState::evaluated;
    // A position with no reads at all is not a 0% measurement.
    const bool covered = value.alternate_reads + value.reference_reads + value.other_reads > 0;
    const bool show_note = !evaluated || !covered;
    for (QWidget* widget : std::initializer_list<QWidget*>{row.reads, row.read_vaf, row.read_bar, row.molecules,
                                                           row.molecule_vaf, row.molecule_bar, row.strands}) {
        widget->setVisible(!show_note);
    }
    row.note->setVisible(show_note);
    row.caution->setVisible(evaluated && covered && !value.caution.isEmpty());
    row.caution->setText(value.caution);
    row.igv->setVisible(value.state != SampleState::waiting && static_cast<bool>(value.open_igv));
    row.name->setToolTip(value.bam_tooltip + (value.diagnostic.isEmpty() ? QString() : "\n\n" + value.diagnostic));
    if (!evaluated) {
        row.note->setText(value.state == SampleState::waiting ? "Waiting…"
            : value.note.isEmpty() ? "Not evaluated in this BAM" : value.note);
        row.note->setToolTip(value.note);
        return;
    }
    if (!covered) {
        row.note->setText(value.note.isEmpty() ? "No usable reads cover this position" : value.note);
        row.note->setToolTip(value.diagnostic);
        return;
    }

    const int read_depth = value.alternate_reads + value.reference_reads;
    row.reads->setText(thousands(value.alternate_reads) + " / " + thousands(read_depth));
    const auto read_vaf = read_depth > 0 ? percent(value.read_vaf) : QString("N/A");
    row.read_vaf->setText(read_vaf);
    auto font = row.read_vaf->font();
    font.setBold(value.present);
    row.read_vaf->setFont(font);
    row.read_bar->set_value(read_depth > 0 ? std::optional(value.read_vaf) : std::nullopt);
    row.read_bar->setToolTip(QString("Read VAF %1: %2 ALT of %3 REF+ALT reads (%4 OTHER/N excluded).\n"
                                     "Bar scale: the first 40% spans 0–10% VAF (tick at 10%); the rest spans 10–100%.")
        .arg(read_vaf).arg(value.alternate_reads).arg(read_depth).arg(value.other_reads)
        + (read_depth == 0 ? "\nNo informative REF or ALT reads." : ""));
    if (value.molecules_available) {
        const int molecule_depth = value.alternate_molecules + value.reference_molecules;
        row.molecules->setText(thousands(value.alternate_molecules) + " / " + thousands(molecule_depth));
        const auto molecule_vaf = molecule_depth > 0 ? percent(value.molecule_vaf) : QString("N/A");
        row.molecule_vaf->setText(molecule_vaf);
        auto molecule_font = row.molecule_vaf->font();
        molecule_font.setBold(value.alternate_molecules > 0);
        row.molecule_vaf->setFont(molecule_font);
        row.molecule_bar->set_value(molecule_depth > 0 ? std::optional(value.molecule_vaf) : std::nullopt);
        row.molecule_bar->setToolTip(QString("Molecule VAF %1: %2 ALT of %3 REF+ALT molecules (%4 ambiguous excluded).\n"
                                             "Bar scale: the first 40% spans 0–10% VAF (tick at 10%); the rest spans 10–100%.")
            .arg(molecule_vaf).arg(value.alternate_molecules).arg(molecule_depth).arg(value.other_molecules)
            + (molecule_depth == 0 ? "\nNo informative REF or ALT molecules." : ""));
    } else {
        row.molecules->setText("N/A");
        row.molecule_vaf->setText("N/A");
        row.molecule_bar->set_value(std::nullopt);
        row.molecule_bar->setToolTip("Molecule counts are unavailable for this BAM with the current molecule grouping.");
    }
    row.strands->setText(QString("%1 / %2").arg(value.alternate_forward).arg(value.alternate_reverse));
    row.reads->setToolTip(value.diagnostic);
    row.read_vaf->setToolTip(value.diagnostic);
    // Absent evidence is shown muted.
    for (auto* text : {row.reads, row.read_vaf}) {
        const char* name = value.present ? "" : "MutedLabel";
        if (text->objectName() != name) {
            text->setObjectName(name);
            text->style()->unpolish(text);
            text->style()->polish(text);
        }
    }
}

}  // namespace bamseek
