#pragma once

#include <bamseek/comparison.hpp>
#include <bamseek/variant_cards.hpp>

#include <QFutureWatcher>
#include <QHash>
#include <QPointer>
#include <QSet>
#include <QMainWindow>
#include <QString>
#include <QStringList>

#include <atomic>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

class QCheckBox;
class QComboBox;
class QLabel;
class QLineEdit;
class QListWidget;
class QListWidgetItem;
class QPlainTextEdit;
class QProgressBar;
class QPushButton;
class QTableWidget;
class QTabWidget;
class QTimer;
class QVBoxLayout;

namespace bamseek {

class IgvCommandReceiver;
class VisualizationPanel;

class MainWindow final : public QMainWindow {
public:
    MainWindow();
    ~MainWindow() override;

protected:
    void dragEnterEvent(QDragEnterEvent* event) override;
    void dropEvent(QDropEvent* event) override;

private:
    friend struct GuiRegressionTests;
    void choose_bams();
    void load_bams();
    void start_bam_preparation(const QStringList& pending, bool clear_manual_input);
    void bams_loaded();
    void enqueue_received_bams(const QStringList& paths);
    void load_queued_receiver_bams();
    void remove_selected_bams();
    void clear_loaded_bams();
    void refresh_loaded_bams();
    // The BAM's file name, with parent folders when another loaded BAM shares it.
    [[nodiscard]] QString bam_label(const QString& path) const;
    void set_current_bam(QListWidgetItem* changed_item);
    [[nodiscard]] bool has_results() const;
    void render_all_results();
    void clear_results();
    // What a calculation run covers: the entered variants, the fixed
    // disease-panel hotspots, or the variant pairs picked in the Phasing tab.
    enum class RunKind { variants, disease_panel, phasing };
    void run_queries();
    void run_disease_panel();
    void run_phasing();
    // Phasing tab: one checkable card per entered variant, and the results of
    // the last phasing run as a pair-by-BAM grid plus molecule-level detail.
    void refresh_phasing_variants();
    void update_phasing_selection();
    [[nodiscard]] std::vector<VariantQuery> checked_phasing_variants() const;
    void start_live_phasing();
    void render_phasing();
    void filter_phasing_results();
    // Whether the variant boxes still hold what the last calculation was given.
    [[nodiscard]] bool entered_variants_unchanged() const;
    void refresh_edited_variants();
    // Whether a setting that the last run of this kind depends on was changed since.
    [[nodiscard]] bool settings_changed(RunKind kind) const;
    // What changed since the last run of this kind, as a sentence; empty while its results still apply.
    [[nodiscard]] QString outdated_reason(RunKind kind) const;
    void refresh_outdated_notes();
    void refresh_narrative();
    void start_run(RunKind kind);
    void show_results();
    void render_results();
    void render_variant_cards(QVBoxLayout* layout);
    // NOCALL: entered variants the user suppressed. They keep their cards and
    // rows, dimmed, but leave the comparison narrative and the Phasing,
    // Visualization, and External resources tabs until restored.
    void set_no_call(const VariantQuery& query, bool no_call);
    [[nodiscard]] bool is_no_call(const VariantQuery& query) const;
    void refresh_no_call_views();
    // Result rows in display order: current BAM first, then by BAM and variant.
    [[nodiscard]] std::vector<std::size_t> result_display_order() const;
    void update_comparison_narrative();
    [[nodiscard]] QStringList display_bam_order(QStringList bams) const;
    [[nodiscard]] VariantCardData variant_card_data(const VariantQuery& query, VariantOrigin origin, const QStringList& bams,
                                                    const QString& set_hint = "entered");
    void fill_card_sample(VariantCardSample& sample, const VariantEvidence& evidence) const;
    // Live results while a calculation runs: one card per variant whose rows
    // fill in as each BAM's evidence arrives.
    void start_live_results(const std::vector<ClassifiedVariant>& variants, const QStringList& bams);
    void start_live_disease_panel(const QStringList& bams);
    void drain_live_results();
    // Disease-panel cards, one per hotspot in each disease group. With live set,
    // every row starts waiting and the cards are registered in live_cards_.
    void render_disease_panel(bool live = false);
    void set_run_controls_enabled(bool enabled);
    // Stops the running calculation, keeping every result already finished.
    void stop_run();
    void render_external_resources();
    void refresh_external_resource_rows();
    void select_external_variant(const VariantQuery& query);
    void copy_summary();
    void toggle_theme();
    void apply_theme();
    void apply_theme_colors();
    void set_receiver_enabled(bool enabled);
    void save_analysis_settings();
    void append_received_command(const QString& description);
    void schedule_viewer_update();
    void update_viewer_state();
    // set_hint is "entered" or "panel:<group index>"; it picks the variant
    // list shown in the Visualization tab when the allele is in several lists.
    void show_in_viewer(const VariantQuery& query, const QString& bam_path, const QString& set_hint);
    [[nodiscard]] FilterSettings filters() const;
    [[nodiscard]] bool busy() const;

    QPlainTextEdit* bam_path_{};
    QListWidget* loaded_bams_{};
    QLabel* bam_count_{};
    QLineEdit* minimum_mapq_{};
    QLineEdit* minimum_baseq_{};
    QLineEdit* minimum_phasing_support_{};
    QLineEdit* maximum_phasing_conflict_percent_{};
    QCheckBox* include_duplicates_{};
    QCheckBox* include_secondary_{};
    QCheckBox* include_supplementary_{};
    QComboBox* molecule_mode_{};
    QLineEdit* molecule_tag_{};
    QPlainTextEdit* current_query_text_{};
    QPlainTextEdit* historical_query_text_{};
    QPushButton* clear_current_button_{};
    QPushButton* clear_historical_button_{};
    void update_clear_variant_buttons();
    QPlainTextEdit* summary_text_{};
    QLabel* results_outdated_label_{};
    QWidget* sample_results_container_{};
    QVBoxLayout* sample_results_layout_{};
    std::vector<QTableWidget*> result_tables_;
    QPushButton* results_by_variant_button_{};
    QPushButton* results_by_sample_button_{};
    QWidget* variant_results_view_{};
    QWidget* sample_results_view_{};
    bool results_by_variant_ = true;
    QWidget* phasing_variant_container_{};
    QVBoxLayout* phasing_variant_layout_{};
    struct PhasingChoice {
        VariantQuery query;
        VariantOrigin origin = VariantOrigin::current;
        QString key;
        QCheckBox* box{};
    };
    std::vector<PhasingChoice> phasing_choices_;
    QStringList phasing_checked_keys_;          // Survives edits to the variant boxes.
    QLabel* phasing_selection_label_{};
    QPushButton* phasing_select_same_gene_{};
    QPushButton* phasing_clear_selection_{};
    QCheckBox* phasing_include_local_{};
    QPushButton* phasing_run_button_{};
    QPushButton* phasing_stop_button_{};
    QProgressBar* phasing_progress_{};
    QLabel* phasing_status_{};
    QLabel* phasing_outdated_label_{};
    QWidget* phasing_results_section_{};
    QLabel* phasing_summary_{};
    QTableWidget* phasing_matrix_{};
    QLabel* phasing_empty_label_{};
    QLabel* phasing_title_{};
    QTableWidget* phasing_results_{};
    QWidget* dev_local_phasing_section_{};
    QLabel* dev_local_phasing_summary_{};
    QTableWidget* dev_local_phasing_results_{};
    QTabWidget* tabs_{};
    QLabel* disease_panel_outdated_label_{};
    QWidget* disease_panel_container_{};
    QVBoxLayout* disease_panel_layout_{};
    QPushButton* disease_panel_run_button_{};
    QProgressBar* disease_panel_progress_{};
    QPushButton* disease_panel_stop_button_{};
    QLabel* disease_panel_status_{};
    QComboBox* external_variant_selector_{};
    QLabel* external_variant_identifier_{};
    QLabel* external_parse_status_{};
    QTableWidget* external_resource_table_{};
    QPushButton* external_copy_button_{};
    QPushButton* external_open_button_{};
    QLabel* status_{};
    QProgressBar* progress_{};
    QPushButton* stop_button_{};
    QCheckBox* skip_historical_{};
    QLineEdit* skip_historical_molecules_{};
    QPushButton* run_button_{};
    QPushButton* copy_summary_button_{};
    QPushButton* theme_button_{};
    QPushButton* load_bams_button_{};
    QPushButton* remove_bams_button_{};
    QPushButton* clear_bams_button_{};
    QPlainTextEdit* broadcast_text_{};
    QCheckBox* receiver_enabled_{};
    QLineEdit* receiver_port_{};
    QLineEdit* upstream_port_{};
    QLabel* receiver_status_{};
    IgvCommandReceiver* command_receiver_{};
    VisualizationPanel* visualization_{};
    QTimer* viewer_update_timer_{};
    int visualization_tab_index_ = -1;
    bool dark_mode_ = true;

    BatchEvidence last_batch_;
    QStringList loaded_bam_paths_;
    QHash<QString, QString> bam_labels_;  // Set by refresh_loaded_bams().
    QStringList loaded_index_paths_;
    QStringList preparing_bam_paths_;
    QStringList queued_receiver_bams_;
    QString current_bam_path_;
    std::vector<std::shared_ptr<EvidenceEngine>> loaded_engines_;
    QStringList result_bam_paths_;
    std::vector<VariantOrigin> result_variant_origins_;
    std::vector<VariantEvidence> disease_panel_results_;
    QStringList disease_panel_result_bam_paths_;
    QStringList disease_panel_run_bams_;
    QHash<QString, QString> disease_panel_failures_;  // "variant key\tBAM path" -> why there is no result.
    RunKind run_kind_ = RunKind::variants;
    // The settings of the latest run, and those behind the results on screen.
    FilterSettings run_filters_;
    FilterSettings result_filters_;
    FilterSettings disease_panel_filters_;
    FilterSettings phase_filters_;
    std::vector<PhaseEvidence> phase_results_;
    QStringList phase_result_bam_paths_;
    std::vector<DevLocalPhaseEvidence> dev_local_phase_results_;
    QStringList dev_local_phase_result_bam_paths_;
    std::vector<VariantQuery> phase_run_variants_;  // Checked variants of the last phasing run, in pair order.
    QStringList phase_run_bams_;
    std::vector<VariantQuery> external_variants_;
    int external_tab_index_ = -1;
    int settings_tab_index_ = -1;
    std::unordered_map<std::string, std::unordered_map<std::string, VariantEvidence>> evidence_cache_;
    bool clear_bam_input_after_load_ = false;
    bool refreshing_bam_list_ = false;
    QStringList result_run_bams_;
    std::vector<ClassifiedVariant> result_variants_;  // Every variant of the last run, with or without results.
    QHash<QString, QString> result_skips_;     // "variant key\tBAM path" -> reason the BAM was skipped.
    QHash<QString, QString> result_failures_;  // "variant key\tBAM path" -> why there is no result.

    // Shared between the calculation worker and the UI, which drains it on a timer.
    struct LiveUpdate {
        std::size_t source_index{};
        QString variant_key;
        std::optional<VariantEvidence> evidence;
        QString skipped;  // Set when the BAM was skipped for this variant.
        bool failed = false;
        QString error;  // Why there is no result, when failed.
        bool stopped = false;  // Not looked up because the user stopped the run.
    };
    struct LiveRun {
        std::mutex mutex;
        std::vector<LiveUpdate> updates;
        std::atomic<int> completed{0};
        std::atomic<int> total{0};
        std::atomic<int> skipped{0};
        std::atomic<int> phasing_total{0};      // Phase pairs and dev-local groups, per BAM.
        std::atomic<int> phasing_completed{0};
        std::atomic<bool> cancelled{false};     // Set by Stop: queued jobs are dropped, long phasing aborts.
    };
    std::shared_ptr<LiveRun> live_run_;
    QTimer* live_timer_{};
    QStringList live_run_bams_;                // In worker (engine) order.
    QStringList live_display_bams_;            // Rows of each card.
    QHash<QString, QList<VariantCard*>> live_cards_;
    QSet<QString> no_call_keys_;  // By variant key.
    // Every NOCALL toggle on screen, kept in step when one of them changes.
    struct NoCallView {
        QString key;
        QPointer<VariantCard> card;
        QPointer<QPushButton> button;
    };
    std::vector<NoCallView> no_call_views_;  // By variant key; a panel hotspot can have several.

    struct BamLoadBatch {
        QStringList bams;
        QStringList indexes;
        std::vector<std::shared_ptr<EvidenceEngine>> engines;
        QStringList issues;
    };
    QFutureWatcher<BamLoadBatch> bam_load_watcher_;

    struct MultiBamBatch {
        BatchEvidence batch;
        QStringList result_bams;
        std::vector<VariantOrigin> result_variant_origins;
        std::vector<ClassifiedVariant> variants;
        std::vector<VariantEvidence> disease_panel_results;
        QStringList disease_panel_result_bams;
        std::vector<PhaseEvidence> phase_results;
        QStringList phase_result_bams;
        std::vector<DevLocalPhaseEvidence> dev_local_phase_results;
        QStringList dev_local_phase_result_bams;
        std::vector<VariantQuery> phase_variants;  // The checked variants a phasing run paired up.
        std::unordered_map<std::string, std::unordered_map<std::string, VariantEvidence>> cache_updates;
        std::size_t cache_hits{};
        std::size_t calculations{};
        std::size_t phase_calculations{};
        std::size_t dev_local_phase_calculations{};
        std::size_t skipped{};
        bool stopped = false;                   // The user stopped the run; only finished work is here.
        std::size_t stopped_calculations{};     // Jobs that did not run because of the stop.
        QStringList bams;
        QHash<QString, QString> skips;
        QHash<QString, QString> failures;
    };
    QFutureWatcher<MultiBamBatch> watcher_;
};

}  // namespace bamseek
