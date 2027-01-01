#pragma once

#include <bamseek/comparison.hpp>

#include <QFrame>
#include <QString>
#include <QWidget>

#include <functional>
#include <optional>
#include <vector>

class QLabel;
class QPushButton;

namespace bamseek {

// A horizontal allele-fraction bar. The first 40% of the width spans 0–10%
// so low-level variants stay visible; the rest spans 10–100%.
class VafBar final : public QWidget {
    Q_OBJECT

public:
    explicit VafBar(QWidget* parent = nullptr);

    void set_value(std::optional<double> fraction);
    void set_current(bool current);
    void set_dark(bool dark);
    [[nodiscard]] QSize sizeHint() const override { return {170, 14}; }
    [[nodiscard]] QSize minimumSizeHint() const override { return {48, 12}; }

    // Pixel offset of a fraction within a bar of the given width.
    [[nodiscard]] static double offset(double fraction, double width);

protected:
    void paintEvent(QPaintEvent* event) override;

private:
    friend struct GuiRegressionTests;
    std::optional<double> fraction_;
    bool current_ = true;
    bool dark_ = true;
};

enum class SampleState { waiting, evaluated, skipped, not_evaluated };

struct VariantCardSample {
    QString bam_name;
    QString bam_tooltip;
    bool current = false;
    SampleState state = SampleState::waiting;
    QString note;  // Shown instead of counts when the BAM was skipped or not evaluated.
    bool present = false;
    int alternate_reads{};
    int reference_reads{};
    int other_reads{};
    double read_vaf{};
    int alternate_forward{};
    int alternate_reverse{};
    bool molecules_available = false;
    int alternate_molecules{};
    int reference_molecules{};
    int other_molecules{};
    double molecule_vaf{};
    QString caution;  // Shown under the counts, when they could be misread.
    QString diagnostic;
    std::function<void()> open_igv;
};

struct VariantCardData {
    QString title;        // Gene and protein change, or the genomic position.
    QString coordinates;  // chr:pos REF>ALT and coding change.
    QString coordinates_tooltip;  // Full alleles, when coordinates shortens them.
    QString variant_type;
    VariantOrigin origin = VariantOrigin::both;
    QString badge;        // Replaces the origin badge when set, e.g. for disease-panel hotspots.
    std::vector<VariantCardSample> samples;  // Current BAM first.
    std::function<void()> copy_identifier;
    std::function<void()> open_external;
    // When set, the card has a NOCALL toggle that reports each change here.
    std::function<void(bool)> toggle_no_call;
    bool no_call = false;
};

// One variant with a row per BAM: read and molecule VAFs as numbers and bars.
// Rows can be updated in place, so results show up as they are calculated.
class VariantCard final : public QFrame {
    Q_OBJECT

public:
    VariantCard(const VariantCardData& data, bool dark, QWidget* parent);

    void set_sample(int row, VariantCardSample sample);
    // Checks the NOCALL toggle without reporting it, and dims the rows.
    void set_no_call(bool no_call);
    [[nodiscard]] int rows() const noexcept { return static_cast<int>(rows_.size()); }
    [[nodiscard]] const VariantCardSample& sample(int row) const { return rows_[static_cast<std::size_t>(row)].sample; }
    [[nodiscard]] bool waiting(int row) const;
    [[nodiscard]] int waiting_rows() const;

private:
    friend struct GuiRegressionTests;
    struct Row {
        VariantCardSample sample;
        QLabel* name{};
        QLabel* reads{};
        QLabel* read_vaf{};
        VafBar* read_bar{};
        QLabel* molecules{};
        QLabel* molecule_vaf{};
        VafBar* molecule_bar{};
        QLabel* strands{};
        QLabel* note{};
        QLabel* caution{};
        QPushButton* igv{};
    };
    std::vector<Row> rows_;
    QWidget* body_{};
    QPushButton* no_call_button_{};
};

}  // namespace bamseek
