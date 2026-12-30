#pragma once

#include <bamseek/evidence.hpp>
#include <bamseek/genome_tracks.hpp>

#include <QString>
#include <QWidget>

#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace bamseek {

// The visible genomic window: zero-based, end exclusive, fractional so panning
// and zooming are smooth.
struct Locus {
    QString contig;
    double start{};
    double end{};

    [[nodiscard]] bool valid() const noexcept { return !contig.isEmpty() && end > start; }
    [[nodiscard]] double span() const noexcept { return end - start; }
    [[nodiscard]] double center() const noexcept { return (start + end) / 2.0; }
};

// Horizontal mapping shared by the track view and the base histogram so their
// columns line up exactly.
struct ViewFrame {
    Locus locus;
    int data_left{};
    int data_width{};

    [[nodiscard]] double x(const double position) const noexcept {
        return data_left + (position - locus.start) * data_width / locus.span();
    }
    [[nodiscard]] double position(const double x_pixel) const noexcept {
        return locus.start + (x_pixel - data_left) * locus.span() / data_width;
    }
};

inline constexpr double visibility_window_bases = 30000.0;
inline constexpr double minimum_view_bases = 20.0;

// Native IGV-style tracks: ruler, RefSeq genes, reference sequence (with
// strand flip and three-frame translation), and for each BAM a coverage track
// above its pileup. Reads are never downsampled; soft-clipped bases are shown;
// coverage is colored where an allele exceeds 0.5% of the depth; reads are
// colored by first-of-pair strand or read strand; a center line marks the
// center base.
class TrackView final : public QWidget {
    Q_OBJECT

public:
    explicit TrackView(QWidget* parent = nullptr);

    void set_bams(const QStringList& names, const QList<bool>& current);
    void set_bam_view(int bam, std::shared_ptr<const AlignmentView> view);
    void set_bam_message(int bam, const QString& message);
    void set_reference(const QString& contig, std::int64_t start, std::string bases);
    void set_reference_message(const QString& message);
    void set_genes(std::shared_ptr<const GeneAnnotations> genes, const QString& label);
    void set_genes_message(const QString& message);
    void set_contig_length(std::optional<std::int64_t> length);

    void set_locus(const Locus& locus);
    [[nodiscard]] const Locus& locus() const noexcept { return locus_; }
    [[nodiscard]] ViewFrame frame() const;
    void zoom(double factor, std::optional<double> anchor = std::nullopt);

    void set_expanded(bool expanded);
    [[nodiscard]] bool expanded() const noexcept { return expanded_; }
    void set_color_by_first_of_pair(bool enabled);
    [[nodiscard]] bool color_by_first_of_pair() const noexcept { return first_of_pair_; }
    void set_reverse_strand(bool reverse);
    [[nodiscard]] bool reverse_strand() const noexcept { return reverse_strand_; }
    void set_translation(bool enabled);
    [[nodiscard]] bool translation() const noexcept { return translation_; }
    // Sorts every BAM's rows at this zero-based position, now and whenever new
    // reads arrive, until another sort is set. As in IGV, reads with a
    // non-reference base or a deletion there come first, most frequent allele
    // first, then N, then reference, then reads that do not cover it. With
    // insertion set, reads carrying an insertion right after the position go
    // first. fallback_reference stands in for the reference base while the
    // reference sequence is unavailable.
    void sort_at(std::int64_t position, char fallback_reference = 0, bool insertion = false);

    // Reference base at a zero-based position, or 0 when it is not loaded.
    [[nodiscard]] char reference_base(std::int64_t position) const;

    [[nodiscard]] QSize sizeHint() const override;
    [[nodiscard]] QSize minimumSizeHint() const override;

signals:
    // final is false while a drag is in progress.
    void locus_changed(bool final);
    void hovered(const QString& text);

protected:
    void paintEvent(QPaintEvent* event) override;
    void resizeEvent(QResizeEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;
    void wheelEvent(QWheelEvent* event) override;
    bool event(QEvent* event) override;
    void leaveEvent(QEvent* event) override;

private:
    friend struct GuiRegressionTests;
    struct Bam {
        QString name;
        bool current = false;
        std::shared_ptr<const AlignmentView> view;
        QString message;
        std::vector<std::vector<std::size_t>> rows;  // Alignment indices, each row sorted by start.
        int scroll = 0;                               // Pixels scrolled within the pileup.
    };
    struct Band {
        int top{};
        int height{};
    };
    struct BamGeometry {
        Band title;
        Band coverage;
        Band reads;
    };

    [[nodiscard]] int header_height() const;
    [[nodiscard]] int row_height() const noexcept { return expanded_ ? 14 : 5; }
    [[nodiscard]] std::vector<BamGeometry> bam_geometry() const;
    [[nodiscard]] bool alignments_visible() const noexcept;
    void clamp_locus();
    void pack(Bam& bam);
    void apply_sort(Bam& bam);
    void emit_hover(const QPoint& point);
    [[nodiscard]] QString popup_text(const QPoint& point) const;

    void paint_ruler(QPainter& painter, const ViewFrame& frame) const;
    void paint_genes(QPainter& painter, const ViewFrame& frame, Band band) const;
    void paint_sequence(QPainter& painter, const ViewFrame& frame, Band band) const;
    void paint_coverage(QPainter& painter, const ViewFrame& frame, const Bam& bam, Band band) const;
    void paint_reads(QPainter& painter, const ViewFrame& frame, const Bam& bam, Band band) const;
    void paint_center_line(QPainter& painter, const ViewFrame& frame, int top, int bottom) const;

    std::vector<Bam> bams_;
    Locus locus_;
    std::optional<std::int64_t> contig_length_;
    QString reference_contig_;
    std::int64_t reference_start_{};
    std::string reference_;
    QString reference_message_;
    std::shared_ptr<const GeneAnnotations> genes_;
    QString genes_label_ = "RefSeq genes";
    QString genes_message_;
    bool expanded_ = true;
    bool first_of_pair_ = true;
    bool reverse_strand_ = false;
    bool translation_ = false;
    struct SortSpec {
        std::int64_t position{};
        char fallback_reference = 0;
        bool insertion = false;
    };
    std::optional<SortSpec> sort_;

    QPoint press_point_;
    double press_start_{};
    bool dragging_ = false;
    bool pressed_ = false;
};

// Per-base allele percentages for one BAM, computed with BAM Seek's own
// filters, drawn column-for-column under the track view.
class BaseHistogram final : public QWidget {
    Q_OBJECT

public:
    explicit BaseHistogram(QWidget* parent = nullptr);

    void set_frame(const ViewFrame& frame);
    void set_counts(std::shared_ptr<const AlignmentView> view, const TrackView* reference);
    void set_message(const QString& message);
    [[nodiscard]] QSize sizeHint() const override { return {600, 170}; }

signals:
    void position_selected(const QString& text);
    void recenter(double position);

protected:
    void paintEvent(QPaintEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;

private:
    friend struct GuiRegressionTests;
    [[nodiscard]] std::optional<std::int64_t> position_at(int x) const;
    [[nodiscard]] double y_for(double percent) const;
    [[nodiscard]] int split_y() const;
    [[nodiscard]] QString describe(std::int64_t position) const;

    ViewFrame frame_;
    std::shared_ptr<const AlignmentView> view_;
    const TrackView* reference_ = nullptr;
    QString message_;
    std::optional<std::int64_t> highlighted_;
    double split_fraction_ = 0.42;
    bool dragging_split_ = false;
};

}  // namespace bamseek
