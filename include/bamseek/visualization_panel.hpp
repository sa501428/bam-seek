#pragma once

#include <bamseek/evidence.hpp>
#include <bamseek/query.hpp>
#include <bamseek/track_view.hpp>

#include <QHash>
#include <QList>
#include <QString>
#include <QThreadPool>
#include <QWidget>

#include <memory>
#include <cstdint>
#include <vector>

class QComboBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QTimer;
class QToolButton;
class QTreeWidget;
class QTreeWidgetItem;

namespace bamseek {

struct ViewerBam {
    QString path;
    QString index_path;
    QString name;
    bool current = false;
    QString panel_error;
};

struct ViewerEvidence {
    int alternate{};
    int reference{};
    int other{};
    int depth{};
    double vaf{};
    int alternate_forward{};
    int alternate_reverse{};
    bool present = false;
    bool molecules_available = false;
    int alternate_molecules{};
    int reference_molecules{};
    double molecule_vaf{};
    QString caution;
};

struct ViewerVariant {
    VariantQuery query;
    QString origin;                           // current, historical, both, or panel.
    QString identifier;
    QHash<QString, ViewerEvidence> evidence;  // Keyed by BAM path.
};

struct ViewerVariantSet {
    QString id;  // "entered" or "panel:<index>".
    QString label;
    QString note;
    int issues{};
    QList<ViewerVariant> variants;
};

// The Visualization tab: a variant list, native IGV-style tracks for every
// prepared BAM (current first), and a per-base allele histogram. Reads,
// reference bases, and genes are loaded on background threads with the same
// igv-cpp readers BAM Seek uses for VAF calculation.
class VisualizationPanel final : public QWidget {
    Q_OBJECT

public:
    explicit VisualizationPanel(QWidget* parent = nullptr);
    ~VisualizationPanel() override;

    // Starts loading genes and data; called when the tab is first shown.
    void activate();
    void set_bams(const QList<ViewerBam>& bams);
    void set_filters(const FilterSettings& filters);
    void set_variant_sets(const QList<ViewerVariantSet>& sets, bool calculated);
    // The list and the texts follow the theme. Tracks and histogram always have a white background, as in IGV.
    void set_dark(bool dark);
    void show_variant(const VariantQuery& query, const QString& set_id, const QString& bam_path);

    [[nodiscard]] static QString variant_key(const VariantQuery& query);

private:
    friend struct GuiRegressionTests;
    struct LoadedRange {
        QString contig;
        std::int64_t start{};
        std::int64_t end{};
        QString filters;
        QString source;

        [[nodiscard]] bool covers(const QString& wanted_contig, std::int64_t from, std::int64_t to,
                                  const QString& wanted_filters, const QString& wanted_source) const {
            return contig == wanted_contig && start <= from && end >= to && filters == wanted_filters
                && source == wanted_source;
        }
    };
    struct Worker;

    void build_ui();
    void install_shortcuts();
    // Whether a loaded range holds everything the current locus shows.
    [[nodiscard]] bool covers_locus(const LoadedRange& range, const QString& filters, const QString& source) const;
    void request_data();
    void load_reference(const QString& contig, std::int64_t start, std::int64_t end);
    void load_genes();
    void navigate(const Locus& locus);
    void go_to_text(const QString& text);
    void record_history();
    void move_history(int step);
    void update_locus_text();
    void update_histogram();
    void update_evidence_strip();
    void change_set(const QString& id);
    void rebuild_set_selector();
    void rebuild_variant_list();
    void select_variant(const QString& key, bool navigate_to);
    void move_selection(int step);
    void set_histogram_bam(int bam);
    void sort_at_active();
    void copy_variants();
    void choose_reference();
    void show_help();
    void toast(const QString& text);
    [[nodiscard]] const ViewerVariantSet* current_set() const;
    [[nodiscard]] const ViewerVariant* active_variant() const;
    [[nodiscard]] QString reference_uri() const;
    [[nodiscard]] QString filters_key() const;

    QList<ViewerBam> bams_;
    QList<ViewerVariantSet> sets_;
    bool calculated_ = false;
    bool dark_ = true;
    FilterSettings filters_;
    QString current_set_id_ = "entered";
    QString active_key_;
    int histogram_bam_ = 0;
    bool active_ = false;
    bool initial_selection_done_ = false;

    std::vector<LoadedRange> loaded_;
    std::vector<LoadedRange> pending_;
    // Never reuse a request ID after BAMs are removed or reordered.
    std::uint64_t next_request_id_ = 0;
    std::vector<std::uint64_t> serials_;
    std::vector<std::shared_ptr<const AlignmentView>> views_;
    LoadedRange reference_loaded_;
    LoadedRange reference_pending_;
    int reference_serial_ = 0;
    std::shared_ptr<const GeneAnnotations> genes_;
    bool genes_loading_ = false;

    std::vector<Locus> history_;
    int history_index_ = -1;
    bool moving_history_ = false;

    std::shared_ptr<Worker> worker_;
    QThreadPool pool_;

    QComboBox* set_selector_{};
    QLabel* list_header_{};
    QLabel* set_note_{};
    QTreeWidget* variants_{};
    QPushButton* back_button_{};
    QPushButton* forward_button_{};
    QLineEdit* locus_edit_{};
    QPushButton* squished_button_{};
    QPushButton* expanded_button_{};
    QPushButton* first_of_pair_button_{};
    QPushButton* read_strand_button_{};
    QToolButton* reference_button_{};
    TrackView* tracks_{};
    BaseHistogram* histogram_{};
    QComboBox* histogram_bam_selector_{};
    QLabel* position_info_{};
    QLabel* evidence_strip_{};
    QLabel* hover_label_{};
    QLabel* toast_{};
    QTimer* load_timer_{};
    QTimer* toast_timer_{};
};

}  // namespace bamseek
