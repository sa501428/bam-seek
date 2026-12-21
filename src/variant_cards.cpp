#include <bamseek/variant_cards.hpp>

#include <QFontMetrics>
#include <QFrame>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QLocale>
#include <QPainter>
#include <QPushButton>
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
    painter.setBrush(QColor(dark_ ? "#2b3140" : "#e4e7ee"));
    painter.drawRoundedRect(track, 4, 4);
    if (!fraction_) {
        painter.setPen(QPen(QColor(dark_ ? "#4a5163" : "#c5cad4"), 1, Qt::DashLine));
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
    painter.setPen(QPen(QColor(dark_ ? "#8a92a6" : "#8d95a5"), 1));
    const double tick = track.left() + offset(0.1, track.width());
    painter.drawLine(QPointF(tick, track.top() - 2), QPointF(tick, track.bottom() + 2));
}

QWidget* make_variant_card(const VariantCardData& data, const bool dark, QWidget* parent) {
    auto* card = new QFrame(parent);
    card->setObjectName("SampleCard");
    auto* layout = new QVBoxLayout(card);
    layout->setContentsMargins(14, 10, 14, 12);
    layout->setSpacing(8);

    auto* header = new QHBoxLayout();
    header->setSpacing(8);
    auto* title = label(data.title, card, "SampleName");
    title->setTextInteractionFlags(Qt::TextSelectableByMouse);
    header->addWidget(title);
    auto* coordinates = label(data.coordinates, card, "MutedLabel");
    coordinates->setTextInteractionFlags(Qt::TextSelectableByMouse);
    header->addWidget(coordinates);
    if (!data.variant_type.isEmpty()) header->addWidget(label(data.variant_type, card, "Pill"));
    header->addWidget(label(data.origin == VariantOrigin::current ? "Current only"
                                : data.origin == VariantOrigin::historical ? "Historical only" : "Both",
                            card, data.origin == VariantOrigin::current ? "CategoryCurrent"
                                : data.origin == VariantOrigin::historical ? "CategoryHistorical" : "CategoryBoth"));
    header->addStretch(1);
    auto* copy_button = new QPushButton("Copy identifier", card);
    copy_button->setToolTip("Copy only the structured genomic variant identifier");
    auto* external_button = new QPushButton("External resources", card);
    external_button->setToolTip("Select this variant in the External resources tab");
    header->addWidget(copy_button);
    header->addWidget(external_button);
    if (data.copy_identifier) QObject::connect(copy_button, &QPushButton::clicked, card, data.copy_identifier);
    if (data.open_external) QObject::connect(external_button, &QPushButton::clicked, card, data.open_external);
    layout->addLayout(header);

    auto* grid = new QGridLayout();
    grid->setHorizontalSpacing(12);
    grid->setVerticalSpacing(6);
    const QStringList headings{"Sample", "Reads ALT/depth", "Read VAF", "", "Molecules ALT/depth", "Molecule VAF", "",
                               "ALT F/R", ""};
    for (int column = 0; column < headings.size(); ++column) {
        auto* heading = label(headings[column], card, "MutedLabel");
        if (column == 1 || column == 2 || column == 4 || column == 5 || column == 7) heading->setAlignment(Qt::AlignRight | Qt::AlignVCenter);
        grid->addWidget(heading, 0, column);
    }
    // Fixed widths keep the columns aligned from one card to the next.
    grid->setColumnMinimumWidth(0, 260);
    grid->setColumnMinimumWidth(1, 120);
    grid->setColumnMinimumWidth(2, 62);
    grid->setColumnMinimumWidth(4, 140);
    grid->setColumnMinimumWidth(5, 92);
    grid->setColumnMinimumWidth(7, 76);
    grid->setColumnStretch(0, 1);
    grid->setColumnStretch(3, 2);
    grid->setColumnStretch(6, 2);

    int row = 1;
    for (const auto& sample : data.samples) {
        auto* name_box = new QWidget(card);
        auto* name_layout = new QHBoxLayout(name_box);
        name_layout->setContentsMargins(0, 0, 0, 0);
        name_layout->setSpacing(6);
        name_layout->addWidget(label(sample.current ? "Current" : "Historical", name_box,
                                     sample.current ? "CurrentRole" : "HistoricalRole"));
        auto* name = new QLabel(name_box);
        name->setMinimumWidth(60);
        name->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
        name->setText(QFontMetrics(name->font()).elidedText(sample.bam_name, Qt::ElideMiddle, 180));
        name->setToolTip(sample.bam_tooltip);
        name_layout->addWidget(name, 1);
        grid->addWidget(name_box, row, 0);

        if (!sample.evaluated) {
            auto* missing = label("Not evaluated in this BAM", card, "MutedLabel");
            grid->addWidget(missing, row, 1, 1, 7);
            ++row;
            continue;
        }
        auto* read_bar = new VafBar(card);
        read_bar->set_current(sample.current);
        read_bar->set_dark(dark);
        auto* molecule_bar = new VafBar(card);
        molecule_bar->set_current(sample.current);
        molecule_bar->set_dark(dark);
        const int read_depth = sample.alternate_reads + sample.reference_reads;
        grid->addWidget(value_label(thousands(sample.alternate_reads) + " / " + thousands(read_depth), card), row, 1);
        grid->addWidget(value_label(percent(sample.read_vaf), card, sample.present), row, 2);
        read_bar->set_value(sample.read_vaf);
        read_bar->setToolTip(QString("Read VAF %1: %2 ALT of %3 REF+ALT reads (%4 OTHER/N excluded).\n%5")
            .arg(percent(sample.read_vaf)).arg(sample.alternate_reads).arg(read_depth).arg(sample.other_reads)
            .arg(read_bar->toolTip()));
        grid->addWidget(read_bar, row, 3);
        if (sample.molecules_available) {
            const int molecule_depth = sample.alternate_molecules + sample.reference_molecules;
            grid->addWidget(value_label(thousands(sample.alternate_molecules) + " / " + thousands(molecule_depth), card), row, 4);
            grid->addWidget(value_label(percent(sample.molecule_vaf), card, sample.alternate_molecules > 0), row, 5);
            molecule_bar->set_value(sample.molecule_vaf);
            molecule_bar->setToolTip(QString("Molecule VAF %1: %2 ALT of %3 REF+ALT molecules (%4 ambiguous excluded).\n%5")
                .arg(percent(sample.molecule_vaf)).arg(sample.alternate_molecules).arg(molecule_depth)
                .arg(sample.other_molecules).arg(molecule_bar->toolTip()));
        } else {
            grid->addWidget(value_label("N/A", card), row, 4);
            grid->addWidget(value_label("N/A", card), row, 5);
            molecule_bar->setToolTip("Molecule counts are unavailable for this BAM with the current molecule grouping.");
        }
        grid->addWidget(molecule_bar, row, 6);
        grid->addWidget(value_label(QString("%1 / %2").arg(sample.alternate_forward).arg(sample.alternate_reverse), card), row, 7);
        auto* igv = new QPushButton("Open IGV", card);
        igv->setObjectName("IgvButton");
        igv->setToolTip("Show this variant in the Visualization tab, focused on this BAM");
        if (sample.open_igv) QObject::connect(igv, &QPushButton::clicked, card, sample.open_igv);
        grid->addWidget(igv, row, 8);
        for (int column = 1; column <= 2; ++column) {
            if (auto* item = grid->itemAtPosition(row, column); item != nullptr && item->widget() != nullptr) {
                item->widget()->setToolTip(sample.diagnostic);
            }
        }
        name->setToolTip(sample.bam_tooltip + (sample.diagnostic.isEmpty() ? QString() : "\n\n" + sample.diagnostic));
        if (!sample.present) {
            for (int column = 1; column <= 2; ++column) {
                if (auto* item = grid->itemAtPosition(row, column); item != nullptr && item->widget() != nullptr) {
                    item->widget()->setObjectName("MutedLabel");
                }
            }
        }
        ++row;
    }
    layout->addLayout(grid);
    return card;
}

}  // namespace bamseek
