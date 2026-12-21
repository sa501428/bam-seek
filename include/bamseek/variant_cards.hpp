#pragma once

#include <bamseek/comparison.hpp>

#include <QString>
#include <QWidget>

#include <functional>
#include <optional>
#include <vector>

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
    [[nodiscard]] QSize minimumSizeHint() const override { return {90, 12}; }

    // Pixel offset of a fraction within a bar of the given width.
    [[nodiscard]] static double offset(double fraction, double width);

protected:
    void paintEvent(QPaintEvent* event) override;

private:
    std::optional<double> fraction_;
    bool current_ = true;
    bool dark_ = true;
};

struct VariantCardSample {
    QString bam_name;
    QString bam_tooltip;
    bool current = false;
    bool evaluated = false;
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
    QString diagnostic;
    std::function<void()> open_igv;
};

struct VariantCardData {
    QString title;        // Gene and protein change, or the genomic position.
    QString coordinates;  // chr:pos REF>ALT and coding change.
    QString variant_type;
    VariantOrigin origin = VariantOrigin::both;
    std::vector<VariantCardSample> samples;  // Current BAM first.
    std::function<void()> copy_identifier;
    std::function<void()> open_external;
};

// One variant with a row per BAM: read and molecule VAFs as numbers and bars.
[[nodiscard]] QWidget* make_variant_card(const VariantCardData& data, bool dark, QWidget* parent);

}  // namespace bamseek
