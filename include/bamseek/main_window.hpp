#pragma once

#include <bamseek/comparison.hpp>

#include <QFutureWatcher>
#include <QJsonObject>
#include <QMainWindow>
#include <QString>
#include <QStringList>
#include <QThreadPool>

#include <functional>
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
class QWebEngineView;

namespace bamseek {

class IgvCommandReceiver;
class IgvJsServer;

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
    void render_disease_panel();
    void render_external_resources();
    void refresh_external_resource_rows();
    void select_external_variant(const VariantQuery& query);
    void copy_summary();
    void toggle_theme();
    void apply_theme();
    void set_receiver_enabled(bool enabled);
    void save_analysis_settings();
    void append_received_command(const QString& description);
    void schedule_viewer_update();
    void update_viewer_state();
    void ensure_viewer_loaded();
    // set_hint is "entered" or "panel:<group index>"; it picks the variant
    // list shown beside igv.js when the allele appears in several lists.
    void show_in_viewer(const VariantQuery& query, const QString& bam_path, const QString& set_hint);
    void provide_base_counts(int bam, const QString& contig, qint64 start, qint64 end,
                             std::function<void(int, const QByteArray&)> reply);
    [[nodiscard]] QString accept_viewer_variants(const QString& target, const QString& mode, const QString& text);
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
    IgvJsServer* igv_js_server_{};
    QWebEngineView* viewer_view_{};
    QTimer* viewer_update_timer_{};
    int visualization_tab_index_ = -1;
    bool viewer_loaded_ = false;
    QJsonObject viewer_focus_;
    QString viewer_focus_bam_path_;
    int viewer_focus_serial_ = 0;
    QStringList viewer_bam_paths_;
    QStringList viewer_index_paths_;
    // Viewer base counts use their own alignment readers on a single worker
    // thread so they never share a reader with a VAF calculation in progress.
    QThreadPool viewer_pool_;
    std::shared_ptr<std::unordered_map<std::string, std::shared_ptr<EvidenceEngine>>> viewer_engines_
        = std::make_shared<std::unordered_map<std::string, std::shared_ptr<EvidenceEngine>>>();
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
