#pragma once

#include <bamseek/comparison.hpp>

#include <QFutureWatcher>
#include <QMainWindow>
#include <QString>
#include <QStringList>

#include <memory>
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
    void choose_bams();
    void load_bams();
    void start_bam_preparation(const QStringList& pending, bool clear_manual_input);
    void bams_loaded();
    void enqueue_received_bams(const QStringList& paths);
    void load_queued_receiver_bams();
    void remove_selected_bams();
    void clear_loaded_bams();
    void refresh_loaded_bams();
    void set_current_bam(QListWidgetItem* changed_item);
    void clear_results();
    void run_queries();
    void show_results();
    void render_results();
    void render_variant_cards(QVBoxLayout* layout);
    void render_disease_panel();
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
    QPlainTextEdit* summary_text_{};
    QWidget* sample_results_container_{};
    QVBoxLayout* sample_results_layout_{};
    std::vector<QTableWidget*> result_tables_;
    QPushButton* results_by_variant_button_{};
    QPushButton* results_by_sample_button_{};
    QWidget* variant_results_view_{};
    QWidget* sample_results_view_{};
    bool results_by_variant_ = true;
    QWidget* phasing_findings_section_{};
    QLabel* phasing_findings_summary_{};
    QTableWidget* phasing_findings_{};
    QLabel* phasing_title_{};
    QTableWidget* phasing_results_{};
    QWidget* dev_local_phasing_section_{};
    QLabel* dev_local_phasing_summary_{};
    QTableWidget* dev_local_phasing_results_{};
    QTabWidget* tabs_{};
    QWidget* disease_panel_container_{};
    QVBoxLayout* disease_panel_layout_{};
    QComboBox* external_variant_selector_{};
    QLabel* external_variant_identifier_{};
    QLabel* external_parse_status_{};
    QTableWidget* external_resource_table_{};
    QPushButton* external_copy_button_{};
    QPushButton* external_open_button_{};
    QLabel* status_{};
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
    FilterSettings last_filters_;
    QStringList loaded_bam_paths_;
    QStringList loaded_index_paths_;
    QStringList preparing_bam_paths_;
    QStringList queued_receiver_bams_;
    QString current_bam_path_;
    std::vector<std::shared_ptr<EvidenceEngine>> loaded_engines_;
    QStringList result_bam_paths_;
    std::vector<VariantOrigin> result_variant_origins_;
    std::vector<VariantEvidence> disease_panel_results_;
    QStringList disease_panel_result_bam_paths_;
    std::vector<PhaseEvidence> phase_results_;
    QStringList phase_result_bam_paths_;
    std::vector<DevLocalPhaseEvidence> dev_local_phase_results_;
    QStringList dev_local_phase_result_bam_paths_;
    std::vector<VariantQuery> external_variants_;
    int external_tab_index_ = -1;
    int settings_tab_index_ = -1;
    std::unordered_map<std::string, std::unordered_map<std::string, VariantEvidence>> evidence_cache_;
    bool clear_bam_input_after_load_ = false;
    bool refreshing_bam_list_ = false;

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
        std::vector<VariantEvidence> disease_panel_results;
        QStringList disease_panel_result_bams;
        std::vector<PhaseEvidence> phase_results;
        QStringList phase_result_bams;
        std::vector<DevLocalPhaseEvidence> dev_local_phase_results;
        QStringList dev_local_phase_result_bams;
        std::unordered_map<std::string, std::unordered_map<std::string, VariantEvidence>> cache_updates;
        std::size_t cache_hits{};
        std::size_t calculations{};
        std::size_t phase_calculations{};
        std::size_t dev_local_phase_calculations{};
    };
    QFutureWatcher<MultiBamBatch> watcher_;
};

}  // namespace bamseek
