#include <bamseek/track_view.hpp>

#include <QFontDatabase>
#include <QLocale>
#include <QMouseEvent>
#include <QNativeGestureEvent>
#include <QPainter>
#include <QPainterPath>
#include <QToolTip>
#include <QWheelEvent>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <map>
#include <queue>

namespace bamseek {
namespace {

constexpr int name_width = 170;
constexpr int ruler_height = 34;
constexpr int gene_height = 46;
constexpr int sequence_row_height = 15;
constexpr int translation_row_height = 13;
constexpr int bam_title_height = 18;
constexpr int coverage_height = 50;
constexpr int bam_gap = 6;
constexpr int minimum_reads_height = 70;
constexpr double allele_fraction_threshold = 0.005;
constexpr std::int64_t packing_gap = 2;

constexpr std::uint16_t flag_paired = 0x1;
constexpr std::uint16_t flag_proper_pair = 0x2;
constexpr std::uint16_t flag_mate_unmapped = 0x8;
constexpr std::uint16_t flag_reverse = 0x10;
constexpr std::uint16_t flag_mate_reverse = 0x20;
constexpr std::uint16_t flag_first = 0x40;
constexpr std::uint16_t flag_second = 0x80;
constexpr std::uint16_t flag_secondary = 0x100;
constexpr std::uint16_t flag_duplicate = 0x400;
constexpr std::uint16_t flag_supplementary = 0x800;

const QColor background(255, 255, 255);
const QColor name_background(246, 247, 249);
const QColor separator(214, 218, 224);
const QColor muted_text(91, 98, 110);
const QColor text_color(40, 44, 52);
const QColor forward_color(235, 170, 170);
const QColor reverse_color(170, 170, 235);
const QColor coverage_color(175, 175, 175);
const QColor insertion_color(138, 94, 161);
const QColor gene_color(0, 0, 178);

bool same_contig(const std::string& loaded, const QString& requested) {
    const auto key = [](QString name) {
        name = name.toUpper();
        if (name.startsWith("CHR")) name.remove(0, 3);
        return name == "M" ? QString("MT") : name;
    };
    return key(QString::fromStdString(loaded)) == key(requested);
}

QColor base_color(const char base) {
    switch (std::toupper(static_cast<unsigned char>(base))) {
        case 'A': return {0, 150, 0};
        case 'C': return {0, 0, 255};
        case 'G': return {209, 113, 5};
        case 'T': return {255, 0, 0};
        default: return {110, 110, 110};
    }
}

// Darker than the blocks, so that letters can be read on white and on a read.
QColor letter_color(const char base) {
    switch (std::toupper(static_cast<unsigned char>(base))) {
        case 'A': return {0, 110, 0};
        case 'C': return {0, 0, 255};
        case 'G': return {150, 72, 0};
        case 'T': return {190, 0, 0};
        default: return {90, 90, 90};
    }
}

// IGV-style base-quality shading: below 5 nearly transparent, full from 20.
int quality_alpha(const int quality) {
    if (quality >= 20) return 255;
    if (quality < 5) return 40;
    return 40 + (quality - 5) * (215 / 15);
}

char complement(const char base) {
    switch (base) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}

char codon_amino_acid(const char first, const char second, const char third) {
    static const std::string amino = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    const auto index = [](const char base) {
        switch (base) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            default: return -1;
        }
    };
    const int a = index(first);
    const int b = index(second);
    const int c = index(third);
    if (a < 0 || b < 0 || c < 0) return '?';
    return amino[static_cast<std::size_t>(a * 16 + b * 4 + c)];
}

QString thousands(const std::int64_t value) { return QLocale(QLocale::English).toString(static_cast<qlonglong>(value)); }

std::int64_t leading_clip(const igv::Alignment& alignment) {
    std::int64_t clip = 0;
    for (const auto& operation : alignment.cigar) {
        if (operation.operation == 'S') clip += operation.length;
        else if (operation.operation != 'H') break;
    }
    return clip;
}

std::int64_t trailing_clip(const igv::Alignment& alignment) {
    std::int64_t clip = 0;
    for (auto operation = alignment.cigar.rbegin(); operation != alignment.cigar.rend(); ++operation) {
        if (operation->operation == 'S') clip += operation->length;
        else if (operation->operation != 'H') break;
    }
    return clip;
}

std::int64_t display_start(const igv::Alignment& alignment) { return alignment.interval.start - leading_clip(alignment); }
std::int64_t display_end(const igv::Alignment& alignment) { return alignment.interval.end + trailing_clip(alignment); }

bool reverse(const igv::Alignment& alignment) { return (alignment.flags & flag_reverse) != 0; }

// Strand of the first read in the pair; unpaired reads use their own strand.
bool first_of_pair_reverse(const igv::Alignment& alignment) {
    if ((alignment.flags & flag_paired) == 0 || (alignment.flags & flag_first) != 0) return reverse(alignment);
    if ((alignment.flags & flag_second) != 0) return (alignment.flags & flag_mate_reverse) != 0;
    return reverse(alignment);
}

QString cigar_text(const igv::Alignment& alignment) {
    QString text;
    for (const auto& operation : alignment.cigar) text += QString::number(operation.length) + QChar(operation.operation);
    return text.isEmpty() ? "*" : text;
}

struct BaseAt {
    enum Kind { none, base, deletion } kind = none;
    char value{};
    int quality{};
};

BaseAt base_at(const igv::Alignment& alignment, const std::int64_t position) {
    auto reference_position = alignment.interval.start;
    std::size_t read_position = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        switch (operation.operation) {
            case 'M': case '=': case 'X':
                if (position >= reference_position && position < reference_position + length) {
                    const auto offset = read_position + static_cast<std::size_t>(position - reference_position);
                    if (offset >= alignment.sequence.size()) return {};
                    const int quality = offset < alignment.qualities.size()
                        ? static_cast<int>(static_cast<unsigned char>(alignment.qualities[offset])) - 33 : 0;
                    return {BaseAt::base, static_cast<char>(std::toupper(static_cast<unsigned char>(alignment.sequence[offset]))), quality};
                }
                reference_position += length;
                read_position += static_cast<std::size_t>(length);
                break;
            case 'D':
                if (position >= reference_position && position < reference_position + length) return {BaseAt::deletion, '-', 0};
                reference_position += length;
                break;
            case 'N':
                reference_position += length;
                break;
            case 'I': case 'S':
                read_position += static_cast<std::size_t>(length);
                break;
            default:
                break;
        }
    }
    return {};
}

// Inserted bases that follow the reference base at position, if any.
std::optional<std::string> insertion_after(const igv::Alignment& alignment, const std::int64_t position) {
    auto reference_position = alignment.interval.start;
    std::size_t read_position = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        switch (operation.operation) {
            case 'M': case '=': case 'X':
                reference_position += length;
                read_position += static_cast<std::size_t>(length);
                break;
            case 'D': case 'N':
                reference_position += length;
                break;
            case 'I': {
                if (reference_position == position + 1) {
                    std::string inserted;
                    for (std::int64_t i = 0; i < length && read_position + static_cast<std::size_t>(i) < alignment.sequence.size(); ++i) {
                        inserted += static_cast<char>(std::toupper(static_cast<unsigned char>(
                            alignment.sequence[read_position + static_cast<std::size_t>(i)])));
                    }
                    return inserted;
                }
                read_position += static_cast<std::size_t>(length);
                break;
            }
            case 'S':
                read_position += static_cast<std::size_t>(length);
                break;
            default:
                break;
        }
        if (reference_position > position + 1) break;
    }
    return std::nullopt;
}

// Keep SAM '=' separate from N while reference data is in flight. The
// counts can be rendered against a new reference without reloading the BAM.
int count_for(const BaseCountWindow& window, const std::size_t index, const char base, const char reference) {
    const int matches = base == reference ? window.reference_matches[index] : 0;
    switch (base) {
        case 'A': return window.a[index] + matches;
        case 'C': return window.c[index] + matches;
        case 'G': return window.g[index] + matches;
        case 'T': return window.t[index] + matches;
        case '=': return reference == 0 || reference == 'N' ? window.reference_matches[index] : 0;
        default: return window.n[index];
    }
}

int base_depth(const BaseCountWindow& counts, const std::size_t i) {
    return counts.a[i] + counts.c[i] + counts.g[i] + counts.t[i] + counts.n[i] + counts.reference_matches[i];
}

double nice_tick(const double raw) {
    const double magnitude = std::pow(10.0, std::floor(std::log10(std::max(raw, 1.0))));
    for (const double step : {1.0, 2.0, 5.0, 10.0}) {
        if (step * magnitude >= raw) return step * magnitude;
    }
    return 10.0 * magnitude;
}

}  // namespace

TrackView::TrackView(QWidget* parent) : QWidget(parent) {
    setMouseTracking(true);
    setAttribute(Qt::WA_OpaquePaintEvent);
    setFocusPolicy(Qt::ClickFocus);
    setAttribute(Qt::WA_AcceptTouchEvents, false);
}

QSize TrackView::sizeHint() const { return {1000, 700}; }

QSize TrackView::minimumSizeHint() const {
    const int per_bam = bam_title_height + coverage_height + minimum_reads_height + bam_gap;
    return {name_width + 200, header_height() + std::max<int>(1, static_cast<int>(bams_.size())) * per_bam};
}

void TrackView::set_bams(const QStringList& names, const QList<bool>& current) {
    bams_.clear();
    for (qsizetype i = 0; i < names.size(); ++i) {
        Bam bam;
        bam.name = names[i];
        bam.current = current.value(i);
        bams_.push_back(std::move(bam));
    }
    updateGeometry();
    update();
}

void TrackView::set_bam_view(const int bam, std::shared_ptr<const AlignmentView> view) {
    if (bam < 0 || bam >= static_cast<int>(bams_.size())) return;
    if (view && !same_contig(view->contig, locus_.contig)) view.reset();
    auto& track = bams_[static_cast<std::size_t>(bam)];
    if (view && track.view == view) return;
    track.view = std::move(view);
    track.message.clear();
    pack(track);
    if (sort_) apply_sort(track);
    update();
}

void TrackView::set_bam_message(const int bam, const QString& message) {
    if (bam < 0 || bam >= static_cast<int>(bams_.size())) return;
    bams_[static_cast<std::size_t>(bam)].message = message;
    update();
}

void TrackView::set_reference(const QString& contig, const std::int64_t start, std::string bases) {
    reference_contig_ = contig;
    reference_start_ = start;
    reference_ = std::move(bases);
    reference_message_.clear();
    for (auto& bam : bams_) {
        if (sort_) apply_sort(bam);
    }
    update();
}

void TrackView::set_reference_message(const QString& message) {
    reference_message_ = message;
    update();
}

void TrackView::set_genes(std::shared_ptr<const GeneAnnotations> genes, const QString& label) {
    genes_ = std::move(genes);
    genes_label_ = label;
    genes_message_.clear();
    update();
}

void TrackView::set_genes_message(const QString& message) {
    genes_message_ = message;
    update();
}

void TrackView::set_contig_length(const std::optional<std::int64_t> length) {
    contig_length_ = length;
    clamp_locus();
    update();
}

void TrackView::set_locus(const Locus& locus) {
    const bool contig_changed = locus.contig != locus_.contig;
    locus_ = locus;
    if (contig_changed) {
        contig_length_.reset();
        // Keep the reference bases: reference_base() ignores them on another
        // contig, and the panel does not load them again if the user returns.
        for (auto& bam : bams_) {
            bam.view.reset();
            bam.rows.clear();
            bam.message.clear();
            bam.scroll = 0;
        }
    }
    clamp_locus();
    update();
}

void TrackView::clamp_locus() {
    if (!locus_.valid()) return;
    double span = std::max(locus_.span(), minimum_view_bases);
    if (contig_length_) span = std::min(span, static_cast<double>(*contig_length_));
    double start = locus_.center() - span / 2.0;
    start = std::max(0.0, start);
    if (contig_length_) start = std::min(start, static_cast<double>(*contig_length_) - span);
    locus_.start = std::max(0.0, start);
    locus_.end = locus_.start + span;
}

ViewFrame TrackView::frame() const {
    return {locus_, name_width, std::max(1, width() - name_width - 1)};
}

void TrackView::zoom(const double factor, const std::optional<double> anchor) {
    if (!locus_.valid()) return;
    const double center = anchor.value_or(locus_.center());
    const double span = locus_.span() / factor;
    const double ratio = (center - locus_.start) / locus_.span();
    locus_.start = center - span * ratio;
    locus_.end = locus_.start + span;
    if (!anchor) {
        locus_.start = center - span / 2.0;
        locus_.end = center + span / 2.0;
    }
    clamp_locus();
    update();
    emit locus_changed(true);
}

void TrackView::set_expanded(const bool expanded) {
    expanded_ = expanded;
    for (auto& bam : bams_) bam.scroll = 0;
    update();
}

void TrackView::set_color_by_first_of_pair(const bool enabled) {
    first_of_pair_ = enabled;
    update();
}

void TrackView::set_reverse_strand(const bool reverse_strand) {
    reverse_strand_ = reverse_strand;
    update();
}

void TrackView::set_translation(const bool enabled) {
    translation_ = enabled;
    updateGeometry();
    update();
}

void TrackView::sort_at(const std::int64_t position, const char fallback_reference, const bool insertion) {
    sort_ = SortSpec{position, static_cast<char>(std::toupper(static_cast<unsigned char>(fallback_reference))), insertion};
    for (auto& bam : bams_) {
        apply_sort(bam);
        bam.scroll = 0;
    }
    update();
}

char TrackView::reference_base(const std::int64_t position) const {
    if (reference_.empty() || reference_contig_ != locus_.contig) return 0;
    const auto offset = position - reference_start_;
    if (offset < 0 || offset >= static_cast<std::int64_t>(reference_.size())) return 0;
    return reference_[static_cast<std::size_t>(offset)];
}

int TrackView::header_height() const {
    return ruler_height + gene_height + sequence_row_height + (translation_ ? 3 * translation_row_height : 0) + 4;
}

bool TrackView::alignments_visible() const noexcept {
    return locus_.valid() && locus_.span() <= visibility_window_bases;
}

std::vector<TrackView::BamGeometry> TrackView::bam_geometry() const {
    std::vector<BamGeometry> result;
    if (bams_.empty()) return result;
    const int top = header_height();
    const int available = std::max(0, height() - top);
    const int count = static_cast<int>(bams_.size());
    const int per_bam = std::max(bam_title_height + coverage_height + minimum_reads_height + bam_gap, available / count);
    for (int i = 0; i < count; ++i) {
        const int base = top + i * per_bam;
        BamGeometry geometry;
        geometry.title = {base, bam_title_height};
        geometry.coverage = {base + bam_title_height, coverage_height};
        geometry.reads = {base + bam_title_height + coverage_height + 2,
                          per_bam - bam_title_height - coverage_height - 2 - bam_gap};
        result.push_back(geometry);
    }
    return result;
}

void TrackView::pack(Bam& bam) {
    bam.rows.clear();
    if (!bam.view) return;
    const auto& alignments = bam.view->alignments;
    std::vector<std::size_t> order(alignments.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](const std::size_t lhs, const std::size_t rhs) {
        return display_start(alignments[lhs]) < display_start(alignments[rhs]);
    });
    // First-fit by row index: rows whose last read ended are returned to a
    // free pool, and each read takes the lowest free row.
    using Busy = std::pair<std::int64_t, std::size_t>;
    std::priority_queue<Busy, std::vector<Busy>, std::greater<>> busy;
    std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<>> free_rows;
    for (const auto index : order) {
        const auto start = display_start(alignments[index]);
        while (!busy.empty() && busy.top().first + packing_gap <= start) {
            free_rows.push(busy.top().second);
            busy.pop();
        }
        std::size_t row;
        if (!free_rows.empty()) {
            row = free_rows.top();
            free_rows.pop();
        } else {
            row = bam.rows.size();
            bam.rows.emplace_back();
        }
        bam.rows[row].push_back(index);
        busy.emplace(display_end(alignments[index]), row);
    }
}

void TrackView::apply_sort(Bam& bam) {
    if (!bam.view || !sort_) return;
    const auto position = sort_->position;
    const auto& alignments = bam.view->alignments;

    // The alignment of each row that covers the position, if any.
    std::vector<const igv::Alignment*> covering(bam.rows.size(), nullptr);
    for (std::size_t row = 0; row < bam.rows.size(); ++row) {
        for (const auto index : bam.rows[row]) {
            const auto& alignment = alignments[index];
            if (alignment.interval.start > position) break;
            if (alignment.interval.end <= position) continue;
            covering[row] = &alignment;
            break;
        }
    }

    char reference = reference_base(position);
    if (reference == 0) reference = sort_->fallback_reference;
    if (reference == 0) {
        // No reference at all: treat the most common base as reference.
        std::map<char, int> bases;
        for (const auto* alignment : covering) {
            if (alignment == nullptr) continue;
            const auto at = base_at(*alignment, position);
            if (at.kind == BaseAt::base) ++bases[at.value];
        }
        int best = 0;
        for (const auto& [base, count] : bases) {
            if (count > best) {
                best = count;
                reference = base;
            }
        }
    }

    // Groups, top to bottom: insertion carriers (insertion sorts only); a
    // non-reference base or deletion; N; reference; not covered. Within the
    // first two, the most frequent allele comes first, then higher quality.
    struct Key {
        int group = 4;
        int frequency = 0;
        std::string allele;
        int quality = 0;
    };
    std::vector<Key> keys(bam.rows.size());
    std::map<std::string, int> frequency;
    for (std::size_t row = 0; row < bam.rows.size(); ++row) {
        const auto* alignment = covering[row];
        if (alignment == nullptr) continue;
        auto& key = keys[row];
        if (sort_->insertion) {
            if (auto inserted = insertion_after(*alignment, position)) {
                key = {0, 0, "+" + *inserted, 0};
                ++frequency[key.allele];
                continue;
            }
        }
        const auto at = base_at(*alignment, position);
        if (at.kind == BaseAt::deletion) {
            key = {1, 0, "-", 0};
            ++frequency[key.allele];
        } else if (at.kind == BaseAt::base) {
            if (at.value == '=' || at.value == reference) key = {3, 0, {}, at.quality};
            else if (at.value == 'N') key = {2, 0, "N", at.quality};
            else {
                key = {1, 0, std::string(1, at.value), at.quality};
                ++frequency[key.allele];
            }
        }
    }
    for (auto& key : keys) {
        if (key.group <= 1) key.frequency = frequency[key.allele];
    }
    std::vector<std::size_t> order(bam.rows.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](const std::size_t lhs, const std::size_t rhs) {
        const auto& a = keys[lhs];
        const auto& b = keys[rhs];
        if (a.group != b.group) return a.group < b.group;
        if (a.frequency != b.frequency) return a.frequency > b.frequency;
        if (a.allele != b.allele) return a.allele < b.allele;
        return a.quality > b.quality;
    });
    std::vector<std::vector<std::size_t>> sorted;
    sorted.reserve(order.size());
    for (const auto row : order) sorted.push_back(std::move(bam.rows[row]));
    bam.rows = std::move(sorted);
}

void TrackView::resizeEvent(QResizeEvent* event) {
    QWidget::resizeEvent(event);
    emit locus_changed(true);
}

void TrackView::paintEvent(QPaintEvent*) {
    QPainter painter(this);
    painter.fillRect(rect(), background);
    auto mono = QFontDatabase::systemFont(QFontDatabase::FixedFont);
    mono.setPointSizeF(std::max(8.0, mono.pointSizeF() - 1.0));
    painter.setFont(mono);
    painter.fillRect(0, 0, name_width, height(), name_background);
    painter.setPen(separator);
    painter.drawLine(name_width - 1, 0, name_width - 1, height());

    if (!locus_.valid()) {
        painter.setPen(muted_text);
        painter.drawText(rect().adjusted(name_width + 16, 0, 0, 0), Qt::AlignVCenter | Qt::AlignLeft,
                         "Select a variant or enter a locus to view alignments.");
        return;
    }
    const auto view_frame = frame();
    paint_ruler(painter, view_frame);
    paint_genes(painter, view_frame, {ruler_height, gene_height});
    paint_sequence(painter, view_frame, {ruler_height + gene_height,
        sequence_row_height + (translation_ ? 3 * translation_row_height : 0)});
    painter.setPen(separator);
    painter.drawLine(0, header_height() - 2, width(), header_height() - 2);

    if (bams_.empty()) {
        painter.setPen(muted_text);
        painter.drawText(QRect(name_width + 16, header_height() + 10, width() - name_width - 20, 40),
                         Qt::AlignLeft | Qt::AlignTop,
                         "Add BAMs in the VAF workspace to see their coverage and reads here.");
        return;
    }
    const auto geometry = bam_geometry();
    for (std::size_t i = 0; i < bams_.size(); ++i) {
        const auto& bam = bams_[i];
        const auto& g = geometry[i];
        painter.fillRect(0, g.title.top, width(), g.title.height, QColor(234, 238, 244));
        painter.setPen(text_color);
        auto bold = painter.font();
        bold.setBold(true);
        painter.setFont(bold);
        const QString role = bam.current ? "current" : "historical";
        painter.drawText(QRect(6, g.title.top, width() - 12, g.title.height), Qt::AlignVCenter | Qt::AlignLeft,
                         painter.fontMetrics().elidedText(bam.name + "  ·  " + role, Qt::ElideMiddle, width() - 12));
        bold.setBold(false);
        painter.setFont(bold);
        paint_coverage(painter, view_frame, bam, g.coverage);
        paint_reads(painter, view_frame, bam, g.reads);
        paint_center_line(painter, view_frame, g.coverage.top, g.reads.top + g.reads.height);
        painter.setPen(separator);
        painter.drawLine(0, g.reads.top + g.reads.height + bam_gap / 2, width(), g.reads.top + g.reads.height + bam_gap / 2);
    }
}

void TrackView::paint_ruler(QPainter& painter, const ViewFrame& frame) const {
    const auto start = static_cast<std::int64_t>(std::floor(frame.locus.start));
    const auto end = static_cast<std::int64_t>(std::ceil(frame.locus.end));
    painter.setPen(text_color);
    painter.drawText(QRect(6, 2, name_width - 10, 16), Qt::AlignLeft | Qt::AlignVCenter, frame.locus.contig);
    painter.setPen(muted_text);
    painter.drawText(QRect(6, 17, name_width - 10, 14), Qt::AlignLeft | Qt::AlignVCenter,
                     thousands(end - start) + " bp");
    const double tick = nice_tick(frame.locus.span() * 95.0 / frame.data_width);
    painter.setPen(QColor(90, 96, 106));
    const auto first = static_cast<std::int64_t>(std::ceil(frame.locus.start / tick) * tick);
    for (double value = static_cast<double>(first); value <= frame.locus.end; value += tick) {
        // Ticks mark 1-based positions at the center of their base.
        const double x = frame.x(value - 0.5);
        if (x < frame.data_left) continue;
        painter.drawLine(QPointF(x, ruler_height - 10), QPointF(x, ruler_height - 2));
        painter.drawText(QRectF(x - 60, 4, 120, 16), Qt::AlignCenter, thousands(static_cast<std::int64_t>(value)));
    }
    painter.setPen(separator);
    painter.drawLine(frame.data_left, ruler_height - 2, width(), ruler_height - 2);
}

void TrackView::paint_genes(QPainter& painter, const ViewFrame& frame, const Band band) const {
    painter.setPen(text_color);
    painter.drawText(QRect(6, band.top, name_width - 10, band.height), Qt::AlignLeft | Qt::AlignVCenter, genes_label_);
    painter.save();
    painter.setClipRect(frame.data_left, band.top, frame.data_width, band.height);
    if (!genes_) {
        painter.setPen(muted_text);
        painter.drawText(QRect(frame.data_left + 8, band.top, frame.data_width - 16, band.height),
                         Qt::AlignLeft | Qt::AlignVCenter,
                         genes_message_.isEmpty() ? QString("Loading genes…") : genes_message_);
        painter.restore();
        return;
    }
    const auto view_start = static_cast<std::int64_t>(std::floor(frame.locus.start));
    const auto view_end = static_cast<std::int64_t>(std::ceil(frame.locus.end));
    const auto transcripts = genes_->overlapping(frame.locus.contig.toStdString(), view_start, view_end);
    const int mid = band.top + 16;
    std::map<std::string, std::pair<double, double>> labels;
    for (const auto* transcript : transcripts) {
        const double x0 = std::max<double>(frame.data_left, frame.x(static_cast<double>(transcript->start)));
        const double x1 = std::min<double>(frame.data_left + frame.data_width, frame.x(static_cast<double>(transcript->end)));
        painter.setPen(QPen(gene_color, 1));
        painter.drawLine(QPointF(x0, mid), QPointF(x1, mid));
        // Strand chevrons along the intron line.
        for (double x = x0 + 12; x < x1 - 6; x += 24) {
            const double d = transcript->reverse ? 3 : -3;
            painter.drawLine(QPointF(x + d, mid - 3), QPointF(x, mid));
            painter.drawLine(QPointF(x + d, mid + 3), QPointF(x, mid));
        }
        for (const auto& [exon_start, exon_end] : transcript->exons) {
            const auto paint_part = [&](const std::int64_t from, const std::int64_t to, const int half) {
                if (to <= from) return;
                const double left = frame.x(static_cast<double>(from));
                const double right = frame.x(static_cast<double>(to));
                painter.fillRect(QRectF(left, mid - half, std::max(1.0, right - left), 2 * half), gene_color);
            };
            const auto coding_from = std::max(exon_start, transcript->coding_start);
            const auto coding_to = std::min(exon_end, transcript->coding_end);
            if (coding_to > coding_from) {
                paint_part(exon_start, coding_from, 4);
                paint_part(coding_from, coding_to, 8);
                paint_part(coding_to, exon_end, 4);
            } else {
                paint_part(exon_start, exon_end, 4);
            }
        }
        auto& label = labels[transcript->gene];
        if (label.first == 0 && label.second == 0) label = {x0, x1};
        else label = {std::min(label.first, x0), std::max(label.second, x1)};
    }
    painter.setPen(gene_color);
    for (const auto& [gene, span] : labels) {
        painter.drawText(QRectF((span.first + span.second) / 2 - 80, mid + 9, 160, 16), Qt::AlignCenter,
                         QString::fromStdString(gene));
    }
    painter.restore();
}

void TrackView::paint_sequence(QPainter& painter, const ViewFrame& frame, const Band band) const {
    painter.setPen(text_color);
    painter.drawText(QRect(6, band.top, name_width - 10, sequence_row_height), Qt::AlignLeft | Qt::AlignVCenter,
                     QString("Sequence %1").arg(reverse_strand_ ? QChar(0x2190) : QChar(0x2192)));
    if (translation_) {
        painter.setPen(muted_text);
        painter.drawText(QRect(6, band.top + sequence_row_height, name_width - 10, 3 * translation_row_height),
                         Qt::AlignLeft | Qt::AlignVCenter, "Translation (T)");
    }
    painter.save();
    painter.setClipRect(frame.data_left, band.top, frame.data_width, band.height);
    const double pixels_per_base = frame.data_width / frame.locus.span();
    const auto first = static_cast<std::int64_t>(std::floor(frame.locus.start));
    const auto last = static_cast<std::int64_t>(std::ceil(frame.locus.end));
    if (pixels_per_base < 0.25 || reference_base(first) == 0 && reference_base(last - 1) == 0) {
        painter.setPen(muted_text);
        const QString text = pixels_per_base < 0.25 ? QString("Zoom in to see the sequence")
            : !reference_message_.isEmpty() ? reference_message_ : QString("Loading sequence…");
        painter.drawText(QRect(frame.data_left + 8, band.top, frame.data_width - 16, sequence_row_height),
                         Qt::AlignLeft | Qt::AlignVCenter, text);
        painter.restore();
        return;
    }
    const bool letters = pixels_per_base >= 8;
    for (auto position = first; position < last; ++position) {
        char base = reference_base(position);
        if (base == 0) continue;
        if (reverse_strand_) base = complement(base);
        const double x0 = frame.x(static_cast<double>(position));
        const double x1 = frame.x(static_cast<double>(position + 1));
        if (letters) {
            painter.setPen(letter_color(base));
            painter.drawText(QRectF(x0, band.top, x1 - x0, sequence_row_height), Qt::AlignCenter, QString(QChar(base)));
        } else {
            painter.fillRect(QRectF(x0, band.top + 3, std::max(1.0, x1 - x0), sequence_row_height - 6), base_color(base));
        }
    }
    if (translation_ && pixels_per_base >= 1.0) {
        for (int frame_index = 0; frame_index < 3; ++frame_index) {
            const int top = band.top + sequence_row_height + frame_index * translation_row_height;
            // Codons start where position % 3 == frame_index (genome coordinates).
            auto codon_start = first - ((first - frame_index) % 3 + 3) % 3;
            bool shade = false;
            for (; codon_start < last; codon_start += 3) {
                const char b0 = reference_base(codon_start);
                const char b1 = reference_base(codon_start + 1);
                const char b2 = reference_base(codon_start + 2);
                shade = !shade;
                if (b0 == 0 || b1 == 0 || b2 == 0) continue;
                const char amino = reverse_strand_ ? codon_amino_acid(complement(b2), complement(b1), complement(b0))
                                                   : codon_amino_acid(b0, b1, b2);
                const double x0 = frame.x(static_cast<double>(codon_start));
                const double x1 = frame.x(static_cast<double>(codon_start + 3));
                QColor fill = amino == 'M' ? QColor(60, 170, 80) : amino == '*' ? QColor(210, 40, 40)
                    : shade ? QColor(160, 160, 160) : QColor(120, 120, 120);
                painter.fillRect(QRectF(x0, top + 1, x1 - x0, translation_row_height - 2), fill);
                if (x1 - x0 >= 9) {
                    painter.setPen(Qt::white);
                    painter.drawText(QRectF(x0, top, x1 - x0, translation_row_height), Qt::AlignCenter, QString(QChar(amino)));
                }
            }
        }
    }
    painter.restore();
}

void TrackView::paint_coverage(QPainter& painter, const ViewFrame& frame, const Bam& bam, const Band band) const {
    painter.setPen(muted_text);
    painter.drawText(QRect(6, band.top, name_width - 10, band.height), Qt::AlignLeft | Qt::AlignVCenter, "Coverage");
    if (!alignments_visible() || !bam.view || !same_contig(bam.view->contig, locus_.contig)) return;
    const auto& counts = bam.view->coverage;
    const auto first = std::max<std::int64_t>(counts.start, static_cast<std::int64_t>(std::floor(frame.locus.start)));
    const auto last = std::min<std::int64_t>(counts.end, static_cast<std::int64_t>(std::ceil(frame.locus.end)));
    if (first >= last) return;
    int maximum = 1;
    const auto total_at = [&counts](const std::size_t index) {
        return base_depth(counts, index);
    };
    for (auto position = first; position < last; ++position) {
        maximum = std::max(maximum, total_at(static_cast<std::size_t>(position - counts.start)));
    }
    painter.setPen(muted_text);
    painter.drawText(QRect(frame.data_left + 3, band.top, 120, 12), Qt::AlignLeft | Qt::AlignTop,
                     QString("[0 - %1]").arg(maximum));
    painter.save();
    painter.setClipRect(frame.data_left, band.top, frame.data_width, band.height);
    const double pixels_per_base = frame.data_width / frame.locus.span();
    const int bottom = band.top + band.height;
    const double scale = (band.height - 2) / static_cast<double>(maximum);
    if (pixels_per_base >= 1.0) {
        for (auto position = first; position < last; ++position) {
            const auto index = static_cast<std::size_t>(position - counts.start);
            const int total = total_at(index);
            if (total == 0) continue;
            const double x0 = frame.x(static_cast<double>(position));
            const double w = std::max(1.0, frame.x(static_cast<double>(position + 1)) - x0 - (pixels_per_base > 4 ? 1 : 0));
            const char reference = reference_base(position);
            bool mixed = false;
            if (reference != 0) {
                for (const char base : {'A', 'C', 'G', 'T', 'N'}) {
                    if (base != reference && count_for(counts, index, base, reference) > allele_fraction_threshold * total) mixed = true;
                }
            }
            if (!mixed) {
                painter.fillRect(QRectF(x0, bottom - total * scale, w, total * scale), coverage_color);
                continue;
            }
            double y = bottom;
            for (const char base : {'A', 'C', 'G', 'T', 'N'}) {
                const int n = count_for(counts, index, base, reference);
                if (n == 0) continue;
                painter.fillRect(QRectF(x0, y - n * scale, w, n * scale), base_color(base));
                y -= n * scale;
            }
        }
    } else {
        // Zoomed out: one bar per pixel at the deepest base it covers.
        for (int px = 0; px < frame.data_width; ++px) {
            const auto from = std::max(first, static_cast<std::int64_t>(std::floor(frame.position(frame.data_left + px))));
            const auto to = std::min(last, static_cast<std::int64_t>(std::ceil(frame.position(frame.data_left + px + 1))));
            int depth = 0;
            for (auto position = from; position < to; ++position) {
                depth = std::max(depth, total_at(static_cast<std::size_t>(position - counts.start)));
            }
            if (depth > 0) painter.fillRect(QRectF(frame.data_left + px, bottom - depth * scale, 1, depth * scale), coverage_color);
        }
    }
    painter.restore();
}

void TrackView::paint_reads(QPainter& painter, const ViewFrame& frame, const Bam& bam, const Band band) const {
    painter.save();
    painter.setPen(muted_text);
    QString status;
    if (!bam.message.isEmpty()) status = bam.message;
    else if (!alignments_visible()) status = QString("Zoom in to %1 kb or less to see reads.").arg(visibility_window_bases / 1000.0);
    else if (!bam.view || !same_contig(bam.view->contig, locus_.contig)) status = "Loading reads…";
    if (bam.view && same_contig(bam.view->contig, locus_.contig) && alignments_visible()) {
        const QString summary = QString("%1 reads%2").arg(thousands(static_cast<std::int64_t>(bam.view->total_alignments)))
            .arg(bam.view->truncated ? QString(" · showing first %1").arg(thousands(static_cast<std::int64_t>(bam.view->alignments.size()))) : QString());
        painter.drawText(QRect(6, band.top + 2, name_width - 10, 30), Qt::AlignLeft | Qt::AlignTop | Qt::TextWordWrap, summary);
    }
    painter.setClipRect(frame.data_left, band.top, frame.data_width, band.height);
    if (!status.isEmpty()) {
        painter.drawText(QRect(frame.data_left + 8, band.top + 6, frame.data_width - 16, 40),
                         Qt::AlignLeft | Qt::AlignTop | Qt::TextWordWrap, status);
        painter.restore();
        return;
    }
    if (bam.view->alignments.empty()) {
        painter.drawText(QRect(frame.data_left + 8, band.top + 6, frame.data_width - 16, 20), Qt::AlignLeft | Qt::AlignTop,
                         "No reads in this window.");
        painter.restore();
        return;
    }
    const int row_h = row_height();
    const int block_h = expanded_ ? row_h - 2 : row_h - 1;
    const double pixels_per_base = frame.data_width / frame.locus.span();
    const bool letters = pixels_per_base >= 8 && expanded_;
    const auto view_start = frame.locus.start;
    const auto view_end = frame.locus.end;
    auto mono = painter.font();
    QFont small = mono;
    small.setPointSizeF(std::max(7.0, mono.pointSizeF() - 2));
    const int first_row = std::max(0, bam.scroll / row_h);
    const int last_row = std::min(static_cast<int>(bam.rows.size()), (bam.scroll + band.height) / row_h + 1);
    const auto& alignments = bam.view->alignments;

    const auto paint_base = [&](const std::int64_t position, const char base, const int quality, const int y) {
        const double x0 = frame.x(static_cast<double>(position));
        const double x1 = frame.x(static_cast<double>(position + 1));
        QColor color = letters ? letter_color(base) : base_color(base);
        color.setAlpha(quality_alpha(quality));
        if (letters) {
            painter.setPen(color);
            painter.setFont(mono);
            painter.drawText(QRectF(x0, y, x1 - x0, block_h), Qt::AlignCenter, QString(QChar(base)));
        } else {
            painter.fillRect(QRectF(x0, y, std::max(1.0, x1 - x0), block_h), color);
        }
    };

    for (int row = first_row; row < last_row; ++row) {
        const int y = band.top + row * row_h - bam.scroll + 1;
        for (const auto index : bam.rows[static_cast<std::size_t>(row)]) {
            const auto& alignment = alignments[index];
            if (display_start(alignment) >= view_end) break;
            if (display_end(alignment) <= view_start) continue;
            const bool reverse_read = reverse(alignment);
            QColor fill = (first_of_pair_ ? first_of_pair_reverse(alignment) : reverse_read) ? reverse_color : forward_color;
            if (alignment.mapping_quality == 0) fill.setAlpha(70);

            // Aligned blocks first, then deletions, then bases on top.
            auto reference_position = alignment.interval.start;
            std::size_t read_position = 0;
            std::vector<std::pair<std::int64_t, std::int64_t>> blocks;
            for (const auto& operation : alignment.cigar) {
                const auto length = static_cast<std::int64_t>(operation.length);
                switch (operation.operation) {
                    case 'M': case '=': case 'X':
                        blocks.emplace_back(reference_position, reference_position + length);
                        reference_position += length;
                        break;
                    case 'D': case 'N': {
                        const double x0 = frame.x(static_cast<double>(reference_position));
                        const double x1 = frame.x(static_cast<double>(reference_position + length));
                        const double mid = y + block_h / 2.0;
                        painter.setPen(operation.operation == 'D' ? QPen(Qt::black, 1) : QPen(QColor(160, 160, 160), 1));
                        painter.drawLine(QPointF(x0, mid), QPointF(x1, mid));
                        if (operation.operation == 'D' && expanded_ && x1 - x0 > 26) {
                            painter.setFont(small);
                            const QRectF label((x0 + x1) / 2 - 14, y, 28, block_h);
                            painter.fillRect(label.adjusted(4, 1, -4, -1), background);
                            painter.setPen(Qt::black);
                            painter.drawText(label, Qt::AlignCenter, QString::number(length));
                        }
                        reference_position += length;
                        break;
                    }
                    default:
                        break;
                }
            }
            for (const auto& [from, to] : blocks) {
                const double x0 = frame.x(static_cast<double>(from));
                const double x1 = frame.x(static_cast<double>(to));
                painter.fillRect(QRectF(x0, y, std::max(1.0, x1 - x0), block_h), fill);
            }
            // Strand arrow on the outer end of the read.
            if (expanded_ && !blocks.empty()) {
                const double tip = reverse_read ? frame.x(static_cast<double>(blocks.front().first)) - 4
                                                : frame.x(static_cast<double>(blocks.back().second)) + 4;
                const double base_x = reverse_read ? tip + 4 : tip - 4;
                QPainterPath arrow;
                arrow.moveTo(base_x, y);
                arrow.lineTo(tip, y + block_h / 2.0);
                arrow.lineTo(base_x, y + block_h);
                arrow.closeSubpath();
                painter.fillPath(arrow, fill);
            }

            reference_position = alignment.interval.start;
            read_position = 0;
            bool leading = true;
            std::vector<std::pair<std::int64_t, std::int64_t>> insertions;
            for (const auto& operation : alignment.cigar) {
                const auto length = static_cast<std::int64_t>(operation.length);
                switch (operation.operation) {
                    case 'S': {
                        // Soft-clipped bases are always drawn, positioned
                        // where they would align.
                        const auto clip_start = leading ? reference_position - length : reference_position;
                        for (std::int64_t i = 0; i < length; ++i) {
                            const auto offset = read_position + static_cast<std::size_t>(i);
                            if (offset >= alignment.sequence.size()) break;
                            const auto position = clip_start + i;
                            if (position + 1 < view_start || position > view_end) continue;
                            const int quality = offset < alignment.qualities.size()
                                ? static_cast<int>(static_cast<unsigned char>(alignment.qualities[offset])) - 33 : 30;
                            paint_base(position, static_cast<char>(std::toupper(static_cast<unsigned char>(alignment.sequence[offset]))),
                                       quality, y);
                        }
                        read_position += static_cast<std::size_t>(length);
                        break;
                    }
                    case 'M': case '=': case 'X':
                        leading = false;
                        for (std::int64_t i = 0; i < length; ++i) {
                            const auto position = reference_position + i;
                            if (position + 1 < view_start) continue;
                            if (position > view_end) break;
                            const auto offset = read_position + static_cast<std::size_t>(i);
                            if (offset >= alignment.sequence.size()) break;
                            const char base = static_cast<char>(std::toupper(static_cast<unsigned char>(alignment.sequence[offset])));
                            const char reference = reference_base(position);
                            if (reference == 0 || base == '=' || base == reference) continue;
                            const int quality = offset < alignment.qualities.size()
                                ? static_cast<int>(static_cast<unsigned char>(alignment.qualities[offset])) - 33 : 30;
                            paint_base(position, base, quality, y);
                        }
                        reference_position += length;
                        read_position += static_cast<std::size_t>(length);
                        break;
                    case 'I':
                        leading = false;
                        insertions.emplace_back(reference_position, length);
                        read_position += static_cast<std::size_t>(length);
                        break;
                    case 'D': case 'N':
                        leading = false;
                        reference_position += length;
                        break;
                    default:
                        break;
                }
            }
            for (const auto& [position, length] : insertions) {
                const double x = frame.x(static_cast<double>(position));
                const bool label = expanded_ && length > 1 && pixels_per_base >= 3;
                if (label) {
                    painter.setFont(small);
                    const QString text = QString::number(length);
                    const double w = painter.fontMetrics().horizontalAdvance(text) + 4;
                    painter.fillRect(QRectF(x - w / 2, y, w, block_h), insertion_color);
                    painter.setPen(Qt::white);
                    painter.drawText(QRectF(x - w / 2, y, w, block_h), Qt::AlignCenter, text);
                } else {
                    painter.fillRect(QRectF(x - 1, y, 2, block_h), insertion_color);
                }
            }
        }
    }
    painter.setFont(mono);
    // Scroll position indicator for tall pileups.
    const int content = static_cast<int>(bam.rows.size()) * row_h;
    if (content > band.height) {
        const double fraction = static_cast<double>(band.height) / content;
        const int bar = std::max(16, static_cast<int>(band.height * fraction));
        const int offset = static_cast<int>((band.height - bar) * (static_cast<double>(bam.scroll) / (content - band.height)));
        painter.setClipping(false);
        painter.fillRect(width() - 5, band.top + offset, 4, bar, QColor(0, 0, 0, 70));
    }
    painter.restore();
}

void TrackView::paint_center_line(QPainter& painter, const ViewFrame& frame, const int top, const int bottom) const {
    painter.save();
    painter.setClipRect(frame.data_left, top, frame.data_width, bottom - top);
    painter.setPen(QPen(QColor(0, 0, 0, 150), 1));
    const double pixels_per_base = frame.data_width / frame.locus.span();
    const double center = frame.locus.center();
    if (pixels_per_base >= 4) {
        const auto base = std::floor(center);
        painter.drawLine(QPointF(frame.x(base), top), QPointF(frame.x(base), bottom));
        painter.drawLine(QPointF(frame.x(base + 1), top), QPointF(frame.x(base + 1), bottom));
    } else {
        painter.drawLine(QPointF(frame.x(center), top), QPointF(frame.x(center), bottom));
    }
    painter.restore();
}

void TrackView::mousePressEvent(QMouseEvent* event) {
    if (event->button() != Qt::LeftButton || !locus_.valid()) return;
    press_point_ = event->position().toPoint();
    press_start_ = locus_.start;
    pressed_ = true;
    dragging_ = false;
    if (press_point_.x() < name_width) {
        const int top = ruler_height + gene_height;
        if (press_point_.y() >= top && press_point_.y() < top + sequence_row_height) {
            set_reverse_strand(!reverse_strand_);
        }
        pressed_ = false;
    }
}

void TrackView::mouseMoveEvent(QMouseEvent* event) {
    const auto point = event->position().toPoint();
    if (pressed_ && (event->buttons() & Qt::LeftButton)) {
        if (!dragging_ && (point - press_point_).manhattanLength() > 3) {
            dragging_ = true;
            setCursor(Qt::ClosedHandCursor);
        }
        if (dragging_) {
            const double span = locus_.span();
            locus_.start = press_start_ - (point.x() - press_point_.x()) * span / frame().data_width;
            locus_.end = locus_.start + span;
            clamp_locus();
            update();
            emit locus_changed(false);
        }
        return;
    }
    emit_hover(point);
}

void TrackView::mouseReleaseEvent(QMouseEvent* event) {
    if (event->button() != Qt::LeftButton || !pressed_) return;
    pressed_ = false;
    unsetCursor();
    if (dragging_) {
        dragging_ = false;
        emit locus_changed(true);
        return;
    }
    const auto text = popup_text(event->position().toPoint());
    if (!text.isEmpty()) QToolTip::showText(event->globalPosition().toPoint(), text, this);
}

void TrackView::mouseDoubleClickEvent(QMouseEvent* event) {
    if (event->button() != Qt::LeftButton || !locus_.valid() || event->position().x() < name_width) return;
    QToolTip::hideText();
    const double position = frame().position(event->position().x());
    const double span = locus_.span() / 2.0;
    locus_.start = position - span / 2.0;
    locus_.end = position + span / 2.0;
    clamp_locus();
    update();
    emit locus_changed(true);
}

void TrackView::wheelEvent(QWheelEvent* event) {
    if (!locus_.valid()) return;
    const auto delta = event->pixelDelta().isNull() ? event->angleDelta() / 4 : event->pixelDelta();
    if (event->modifiers() & (Qt::ControlModifier | Qt::MetaModifier)) {
        const double factor = std::pow(1.0025, delta.y());
        zoom(factor, frame().position(event->position().x()));
        event->accept();
        return;
    }
    const bool horizontal = std::abs(delta.x()) > std::abs(delta.y()) || (event->modifiers() & Qt::ShiftModifier);
    if (horizontal) {
        const int dx = std::abs(delta.x()) > std::abs(delta.y()) ? delta.x() : delta.y();
        const double span = locus_.span();
        locus_.start -= dx * span / frame().data_width;
        locus_.end = locus_.start + span;
        clamp_locus();
        update();
        emit locus_changed(true);
        event->accept();
        return;
    }
    const int y = static_cast<int>(event->position().y());
    const auto geometry = bam_geometry();
    for (std::size_t i = 0; i < bams_.size(); ++i) {
        const auto& band = geometry[i].reads;
        if (y < geometry[i].title.top || y >= band.top + band.height) continue;
        auto& bam = bams_[i];
        const int content = static_cast<int>(bam.rows.size()) * row_height();
        bam.scroll = std::clamp(bam.scroll - delta.y(), 0, std::max(0, content - band.height));
        update();
        event->accept();
        return;
    }
    event->ignore();
}

bool TrackView::event(QEvent* event) {
    if (event->type() == QEvent::NativeGesture) {
        auto* gesture = static_cast<QNativeGestureEvent*>(event);
        if (gesture->gestureType() == Qt::ZoomNativeGesture && locus_.valid()) {
            zoom(1.0 + gesture->value(), frame().position(gesture->position().x()));
            return true;
        }
    }
    return QWidget::event(event);
}

void TrackView::leaveEvent(QEvent* event) {
    emit hovered({});
    QWidget::leaveEvent(event);
}

void TrackView::emit_hover(const QPoint& point) {
    if (!locus_.valid() || point.x() < name_width) {
        emit hovered({});
        return;
    }
    const auto position = static_cast<std::int64_t>(std::floor(frame().position(point.x())));
    const char base = reference_base(position);
    emit hovered(QString("%1:%2%3").arg(locus_.contig, thousands(position + 1),
                                       base ? QString("  ref %1").arg(QChar(base)) : QString()));
}

QString TrackView::popup_text(const QPoint& point) const {
    if (!locus_.valid() || point.x() < name_width) return {};
    const auto position = static_cast<std::int64_t>(std::floor(frame().position(point.x())));
    const auto geometry = bam_geometry();
    for (std::size_t i = 0; i < bams_.size(); ++i) {
        const auto& bam = bams_[i];
        const auto& g = geometry[i];
        if (!bam.view || !same_contig(bam.view->contig, locus_.contig) || !alignments_visible()) continue;
        if (point.y() >= g.coverage.top && point.y() < g.coverage.top + g.coverage.height) {
            const auto& counts = bam.view->coverage;
            if (position < counts.start || position >= counts.end) return {};
            const auto index = static_cast<std::size_t>(position - counts.start);
            const int total = base_depth(counts, index);
            const auto reference = reference_base(position);
            QString text = QString("<b>%1:%2</b><br>Total count: %3").arg(locus_.contig, thousands(position + 1)).arg(total);
            for (const char base : {'A', 'C', 'G', 'T', 'N'}) {
                const int n = count_for(counts, index, base, reference);
                text += QString("<br>%1: %2 (%3%)").arg(QChar(base)).arg(n)
                            .arg(total ? QString::number(100.0 * n / total, 'f', 1) : QString("0"));
            }
            if (const int unresolved = count_for(counts, index, '=', reference)) {
                text += QString("<br>Reference matches (=): %1").arg(unresolved);
            }
            text += QString("<br>DEL: %1<br>INS: %2").arg(counts.deletions[index]).arg(counts.insertions[index]);
            return text;
        }
        if (point.y() < g.reads.top || point.y() >= g.reads.top + g.reads.height) continue;
        const int row = (point.y() - g.reads.top + bam.scroll) / row_height();
        if (row < 0 || row >= static_cast<int>(bam.rows.size())) return {};
        for (const auto index : bam.rows[static_cast<std::size_t>(row)]) {
            const auto& a = bam.view->alignments[index];
            if (display_start(a) > position) break;
            if (display_end(a) <= position) continue;
            QStringList flags;
            flags << (reverse(a) ? "reverse strand" : "forward strand");
            if (a.flags & flag_paired) flags << ((a.flags & flag_first) ? "first of pair" : (a.flags & flag_second) ? "second of pair" : "paired");
            if (a.flags & flag_proper_pair) flags << "proper pair";
            if (a.flags & flag_mate_unmapped) flags << "mate unmapped";
            if (a.flags & flag_duplicate) flags << "duplicate";
            if (a.flags & flag_secondary) flags << "secondary";
            if (a.flags & flag_supplementary) flags << "supplementary";
            QString text = QString("<b>%1</b><br>%2:%3-%4<br>Mapping quality: %5<br>CIGAR: %6<br>Flags: %7 (%8)")
                .arg(QString::fromStdString(a.name).toHtmlEscaped(), QString::fromStdString(a.interval.contig),
                     thousands(a.interval.start + 1), thousands(a.interval.end))
                .arg(a.mapping_quality).arg(cigar_text(a)).arg(a.flags).arg(flags.join(", "));
            if (a.mate) {
                text += QString("<br>Mate: %1:%2 · insert size %3").arg(QString::fromStdString(a.mate->contig),
                                                                      thousands(a.mate->start + 1)).arg(a.template_length);
            }
            const auto at = base_at(a, position);
            if (at.kind == BaseAt::base) {
                text += QString("<br>Base at %1: <b>%2</b> (quality %3)").arg(thousands(position + 1)).arg(QChar(at.value)).arg(at.quality);
            } else if (at.kind == BaseAt::deletion) {
                text += QString("<br>Deleted at %1").arg(thousands(position + 1));
            }
            for (const auto& tag : a.tags) {
                if (tag.name == "MI" || tag.name == "RX" || tag.name == "NM" || tag.name == "RG" || tag.name == "SA") {
                    text += QString("<br>%1: %2").arg(QString::fromStdString(tag.name),
                                                     QString::fromStdString(tag.value).toHtmlEscaped());
                }
            }
            return text;
        }
        return {};
    }
    return {};
}

// ───────────────────────────── base histogram ─────────────────────────────

namespace {

constexpr int histogram_top = 8;
constexpr int histogram_bottom = 22;
constexpr double histogram_max_bases = 300.0;

const QColor histogram_colors[] = {
    QColor(22, 163, 74),   // A
    QColor(37, 99, 235),   // C
    QColor(185, 131, 0),   // G
    QColor(220, 38, 38),   // T
    QColor(107, 114, 128), // N
    QColor(162, 28, 175),  // deletion
    QColor(8, 145, 178),   // insertion
};

}  // namespace

BaseHistogram::BaseHistogram(QWidget* parent) : QWidget(parent) {
    setMouseTracking(true);
    setMinimumHeight(140);
    setAttribute(Qt::WA_OpaquePaintEvent);
}

void BaseHistogram::set_frame(const ViewFrame& frame) {
    if (frame.locus.contig != frame_.locus.contig) view_.reset();
    frame_ = frame;
    update();
}

void BaseHistogram::set_counts(std::shared_ptr<const AlignmentView> view, const TrackView* reference) {
    if (view && !same_contig(view->contig, frame_.locus.contig)) view.reset();
    if (!view || !view_ || view->contig != view_->contig) highlighted_.reset();
    view_ = std::move(view);
    reference_ = reference;
    message_.clear();
    update();
}

void BaseHistogram::set_message(const QString& message) {
    message_ = message;
    update();
}

int BaseHistogram::split_y() const {
    const int plot = height() - histogram_top - histogram_bottom;
    return histogram_top + static_cast<int>((1.0 - split_fraction_) * plot);
}

// The lower band spans 0–10% so low-level alleles stay visible; the upper band
// spans 10–100%.
double BaseHistogram::y_for(const double percent) const {
    const double plot = height() - histogram_top - histogram_bottom;
    const double top = (1.0 - split_fraction_) * plot;
    const double bottom = split_fraction_ * plot;
    const double split = histogram_top + top;
    const double value = std::clamp(percent, 0.0, 100.0);
    return value <= 10 ? split + (1 - value / 10) * bottom : histogram_top + (1 - (value - 10) / 90) * top;
}

std::optional<std::int64_t> BaseHistogram::position_at(const int x) const {
    if (!view_ || !frame_.locus.valid() || x < frame_.data_left || x > frame_.data_left + frame_.data_width) return std::nullopt;
    const auto position = static_cast<std::int64_t>(std::floor(frame_.position(x)));
    if (position < view_->filtered.start || position >= view_->filtered.end) return std::nullopt;
    return position;
}

void BaseHistogram::paintEvent(QPaintEvent*) {
    QPainter painter(this);
    painter.fillRect(rect(), QColor(250, 251, 253));
    auto mono = QFontDatabase::systemFont(QFontDatabase::FixedFont);
    mono.setPointSizeF(std::max(7.5, mono.pointSizeF() - 2));
    painter.setFont(mono);
    const int left = frame_.data_left;
    const int plot_width = frame_.data_width;
    const int plot_height = height() - histogram_top - histogram_bottom;

    painter.setPen(QColor(70, 76, 86));
    painter.drawText(QRect(6, histogram_top, left - 50, 30), Qt::AlignLeft | Qt::AlignTop | Qt::TextWordWrap,
                     "base %\n(BAM Seek filters)");
    QString placeholder = message_;
    if (placeholder.isEmpty()) {
        if (!frame_.locus.valid()) placeholder = "Select a variant to see per-base allele fractions.";
        else if (frame_.locus.span() > histogram_max_bases) {
            placeholder = QString("Zoom in to %1 bp or fewer to see per-base allele fractions.").arg(histogram_max_bases);
        } else if (!view_ || view_->contig.empty()) placeholder = "Loading base counts…";
    }
    if (!placeholder.isEmpty()) {
        painter.setPen(muted_text);
        painter.drawText(QRect(left + 8, 0, std::max(10, plot_width - 16), height()), Qt::AlignLeft | Qt::AlignVCenter, placeholder);
        return;
    }

    for (const auto& [value, strong] : std::array<std::pair<int, bool>, 7>{{{0, true}, {5, false}, {10, true}, {25, false},
                                                                           {50, true}, {75, false}, {100, true}}}) {
        painter.setPen(strong ? QColor(205, 210, 218) : QColor(230, 233, 238));
        painter.drawLine(QPointF(left, y_for(value)), QPointF(left + plot_width, y_for(value)));
        painter.setPen(muted_text);
        painter.drawText(QRectF(left - 44, y_for(value) - 7, 40, 14), Qt::AlignRight | Qt::AlignVCenter,
                         QString("%1%").arg(value));
    }
    for (const auto& [value, color] : std::array<std::pair<int, QColor>, 2>{{{2, QColor(190, 130, 0)}, {5, QColor(234, 88, 12)}}}) {
        painter.setPen(QPen(color, 1, Qt::DashLine));
        painter.drawLine(QPointF(left, y_for(value)), QPointF(left + plot_width, y_for(value)));
    }
    painter.setPen(QPen(QColor(150, 156, 166), 1, Qt::DotLine));
    painter.drawLine(left, split_y(), left + plot_width, split_y());

    painter.save();
    painter.setClipRect(left, 0, plot_width, height());
    const auto& counts = view_->filtered;
    const auto first = std::max<std::int64_t>(counts.start, static_cast<std::int64_t>(std::floor(frame_.locus.start)));
    const auto last = std::min<std::int64_t>(counts.end, static_cast<std::int64_t>(std::ceil(frame_.locus.end)));
    const auto center = static_cast<std::int64_t>(std::floor(frame_.locus.center()));
    for (auto position = first; position < last; ++position) {
        const auto i = static_cast<std::size_t>(position - counts.start);
        const double x0 = frame_.x(static_cast<double>(position));
        const double x1 = frame_.x(static_cast<double>(position + 1));
        const double bar = x1 - x0;
        const double gap = bar > 4 ? 1 : 0;
        if (position == center) painter.fillRect(QRectF(x0, histogram_top, bar, plot_height), QColor(0, 216, 152, 20));
        const int color_index[] = {4, 5, 3, 2, 1, 0, 4};
        const char bases[] = {'N', '-', 'T', 'G', 'C', 'A', '='};
        const int total = base_depth(counts, i) + counts.deletions[i];
        if (total == 0) continue;
        const char reference = reference_ ? reference_->reference_base(position) : 0;
        double cumulative = 0;
        for (int k = 0; k < 7; ++k) {
            const int value = bases[k] == '-' ? counts.deletions[i] : count_for(counts, i, bases[k], reference);
            if (value == 0) continue;
            const double share = 100.0 * value / total;
            const bool is_reference = bases[k] == '=' || bases[k] == reference;
            const QColor color = is_reference ? QColor(203, 208, 216) : histogram_colors[color_index[k]];
            const double top_y = y_for(cumulative + share);
            painter.fillRect(QRectF(x0 + gap, top_y, bar - 2 * gap, y_for(cumulative) - top_y), color);
            cumulative += share;
        }
        if (counts.insertions[i] > 0) {
            const double share = 100.0 * counts.insertions[i] / total;
            const double w = std::max(1.5, bar * 0.3);
            painter.fillRect(QRectF(x1 - w - gap, y_for(share), w, y_for(0) - y_for(share)), histogram_colors[6]);
        }
        if (counts.n[i] > 0.05 * total) {
            painter.setPen(QColor(40, 44, 52));
            painter.drawText(QRectF(x0 - 6, histogram_top + plot_height, bar + 12, 12), Qt::AlignCenter, QString(QChar(0x2605)));
        }
    }
    if (highlighted_ && *highlighted_ >= first && *highlighted_ < last) {
        const double x0 = frame_.x(static_cast<double>(*highlighted_));
        const double x1 = frame_.x(static_cast<double>(*highlighted_ + 1));
        painter.fillRect(QRectF(x0, histogram_top, x1 - x0, plot_height), QColor(127, 127, 127, 40));
        painter.setPen(QPen(QColor(40, 44, 52), 1.25));
        painter.drawRect(QRectF(x0 + 0.6, histogram_top + 0.6, x1 - x0 - 1.2, plot_height - 1.2));
    }
    painter.setPen(QPen(QColor(0, 160, 110, 160), 1, Qt::DashLine));
    const double center_x = frame_.x(frame_.locus.center());
    painter.drawLine(QPointF(center_x, histogram_top), QPointF(center_x, histogram_top + plot_height));
    painter.restore();

    painter.setPen(muted_text);
    for (const auto position : {first, (first + last) / 2, last - 1}) {
        const double x = (frame_.x(static_cast<double>(position)) + frame_.x(static_cast<double>(position + 1))) / 2;
        painter.drawText(QRectF(x - 50, height() - 14, 100, 12), Qt::AlignCenter, thousands(position + 1));
    }
}

QString BaseHistogram::describe(const std::int64_t position) const {
    if (!view_) return {};
    const auto& counts = view_->filtered;
    if (position < counts.start || position >= counts.end) return {};
    const auto i = static_cast<std::size_t>(position - counts.start);
    const int total = base_depth(counts, i) + counts.deletions[i];
    const char reference = reference_ ? reference_->reference_base(position) : 0;
    const auto count = [&](char base) { return count_for(counts, i, base, reference); };
    const int reference_count = reference != 0 && reference != 'N' ? count(reference) : count('=');
    const int non_reference = total - reference_count - counts.n[i];
    QString text = QString("%1:%2  REF=%3").arg(frame_.locus.contig, thousands(position + 1))
                       .arg(reference ? QString(QChar(reference)) : QString("?"));
    text += QString("  A:%1 C:%2 G:%3 T:%4 del:%5 ins:%6 N:%7").arg(count('A')).arg(count('C')).arg(count('G'))
                .arg(count('T')).arg(counts.deletions[i]).arg(counts.insertions[i]).arg(counts.n[i]);
    if (count('=')) text += QString("  reference matches (=):%1").arg(count('='));
    text += QString("  |  non-ref %1  depth %2").arg(total ? QString::number(100.0 * non_reference / total, 'f', 1) + "%" : QString("—"))
                .arg(total);
    if (counts.low_quality[i] > 0) text += QString("  lowQ %1 (excluded)").arg(counts.low_quality[i]);
    return text;
}

void BaseHistogram::mousePressEvent(QMouseEvent* event) {
    if (event->button() != Qt::LeftButton) return;
    if (std::abs(event->position().y() - split_y()) < 8 && view_) {
        dragging_split_ = true;
        return;
    }
    const auto position = position_at(static_cast<int>(event->position().x()));
    if (!position || frame_.locus.span() > histogram_max_bases) return;
    highlighted_ = position;
    emit position_selected(describe(*position));
    update();
}

void BaseHistogram::mouseMoveEvent(QMouseEvent* event) {
    const double y = event->position().y();
    setCursor(std::abs(y - split_y()) < 8 || dragging_split_ ? Qt::SizeVerCursor : Qt::CrossCursor);
    if (!dragging_split_) return;
    const double plot = height() - histogram_top - histogram_bottom;
    split_fraction_ = std::clamp((histogram_top + plot - y) / plot, 0.15, 0.75);
    update();
}

void BaseHistogram::mouseReleaseEvent(QMouseEvent*) { dragging_split_ = false; }

void BaseHistogram::mouseDoubleClickEvent(QMouseEvent* event) {
    const auto position = position_at(static_cast<int>(event->position().x()));
    if (!position) return;
    highlighted_ = position;
    emit recenter(static_cast<double>(*position) + 0.5);
}

}  // namespace bamseek
