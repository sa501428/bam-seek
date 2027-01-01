#include <bamseek/main_window.hpp>
#include <bamseek/track_view.hpp>
#include <bamseek/variant_cards.hpp>
#include <bamseek/visualization_panel.hpp>

#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QElapsedTimer>
#include <QEvent>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QHeaderView>
#include <QImage>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QMenu>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QRegularExpression>
#include <QScrollArea>
#include <QSemaphore>
#include <QSettings>
#include <QSignalBlocker>
#include <QTabBar>
#include <QTabWidget>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QTimer>
#include <QToolButton>
#include <QTreeWidget>
#include <QtConcurrent>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <utility>

namespace bamseek {

// Friend access keeps scheduling deterministic and lets these tests inspect
// the actual widgets, without network access or changes to the public API.
struct GuiRegressionTests {
    static inline int failures = 0;
    static void expect(const bool condition, const char* message) {
        if (!condition) {
            std::cerr << "FAIL: " << message << '\n';
            ++failures;
        }
    }

    static void posted_results() { QCoreApplication::sendPostedEvents(nullptr, QEvent::MetaCall); }

    static void prepare(VisualizationPanel& panel) {
        panel.active_ = true;
        panel.tracks_->set_locus({"chr1", 100, 150});
        // All tests use local BAMs; no hosted reference or gene requests.
        panel.reference_loaded_ = {"chr1", 0, 1000, {}, panel.reference_uri()};
    }

    static void replaced_bam() {
        QSemaphore first_entered, release_first, second_entered, release_second;
        VisualizationPanel panel;
        panel.pool_.start([&] { first_entered.release(); release_first.acquire(); });
        first_entered.acquire();
        prepare(panel);
        panel.set_bams({{BAM_SEEK_QC_BAM, {}, "A", false}});
        // Stop the worker after A has posted its result but before B can load.
        panel.pool_.start([&] { second_entered.release(); release_second.acquire(); });
        panel.set_bams({});
        panel.set_bams({{BAM_SEEK_VIEWER_B_BAM, {}, "B", false}});
        release_first.release();
        second_entered.acquire();
        posted_results();
        expect(!panel.views_[0] && !panel.tracks_->bams_[0].view,
               "A's delayed result appeared under B's label");
        expect(panel.pending_[0].contig == "chr1", "A's delayed result cleared B's pending request");
        release_second.release();
        panel.pool_.waitForDone();
        posted_results();
        const auto view = panel.views_[0];
        expect(view && view->alignments.size() == 1 && view->alignments.front().name == "B_ONLY",
               "B's own result was not installed after rejecting A");
        expect(panel.pending_[0].contig.isEmpty() && panel.loaded_[0].contig == "chr1",
               "B's completed range was not recorded correctly");
    }

    static void chromosome_navigation() {
        EvidenceEngine engine({.uri = BAM_SEEK_QC_BAM});
        const auto view = std::make_shared<AlignmentView>(engine.alignment_view("chr1", 100, 150, {}));
        TrackView tracks;
        tracks.resize(1000, 700);
        tracks.set_bams({"sample"}, {false});
        tracks.set_locus({"chr1", 100, 150});
        tracks.set_bam_view(0, view);
        const auto coverage_point = [&] {
            return QPoint(static_cast<int>(tracks.frame().x(109.5)), tracks.bam_geometry().front().coverage.top + 1);
        };
        expect(tracks.popup_text(coverage_point()).contains("Total count: 2"), "chr1 coverage did not load");
        tracks.set_locus({"chr2", 100, 150});
        expect(!tracks.bams_[0].view && tracks.popup_text(coverage_point()).isEmpty(),
               "chr1 coverage survived navigation to chr2");
        tracks.set_bam_view(0, view);  // An old callback arriving before the debounce timer.
        expect(!tracks.bams_[0].view, "a late chr1 view was accepted at chr2");
        tracks.set_locus({"1", 100, 150});
        tracks.set_bam_view(0, view);
        expect(tracks.popup_text(coverage_point()).contains("Total count: 2"), "contig aliases no longer display reads");

        BaseHistogram histogram;
        histogram.set_frame({{"chr1", 100, 150}, 200, 800});
        histogram.set_counts(view, &tracks);
        expect(!histogram.describe(109).isEmpty(), "chr1 histogram did not load");
        histogram.set_frame({{"chr2", 100, 150}, 200, 800});
        expect(histogram.describe(109).isEmpty(), "chr1 histogram was relabeled chr2");
        histogram.set_counts(view, &tracks);
        expect(histogram.describe(109).isEmpty(), "a late chr1 histogram was accepted at chr2");

        // A separately loaded reference can arrive after the BAM track.
        auto encoded = std::make_shared<AlignmentView>(*view);
        encoded->filtered.a[9] = 0;
        encoded->filtered.reference_matches[9] = 9;
        encoded->filtered.t[9] = 1;
        histogram.set_frame({{"chr1", 100, 150}, 200, 800});
        histogram.set_counts(encoded, &tracks);
        expect(histogram.describe(109).contains("reference matches (=):9"), "unresolved SEQ = matches were dropped");
        tracks.set_reference("1", 100, std::string(50, 'G'));
        expect(histogram.describe(109).contains("G:9 T:1") && histogram.describe(109).contains("non-ref 10.0%"),
               "the histogram did not resolve SEQ = matches after the reference arrived");

        VisualizationPanel panel;
        prepare(panel);
        panel.set_bams({{BAM_SEEK_QC_BAM, {}, "A", false}});
        panel.pool_.waitForDone();  // Leave the chr1 completion queued on the UI thread.
        panel.navigate({"chr2", 100, 150});
        posted_results();
        expect(!panel.tracks_->bams_[0].view, "a completion before the next request drew the previous contig");
        panel.navigate({"chr1", 100, 150});
        panel.request_data();
        expect(panel.tracks_->bams_[0].view && panel.tracks_->bams_[0].view->contig == "chr1",
               "returning to a cached contig left the tracks empty");
    }

    // Loads chr1, leaves for another locus, and returns while that load is
    // still running (or, without a request, before it starts).
    static void late_results() {
        QTemporaryDir directory;
        const auto fasta = directory.filePath("reference.fa");
        std::ofstream(fasta.toStdString()) << ">chr1\n" << std::string(1000, 'A') << "\n>chr2\n" << std::string(1000, 'C') << '\n';
        QSettings().setValue("visualization/reference_path", fasta);
        const Locus home{"chr1", 100, 150};
        struct Trip { Locus away; bool request; };
        for (const auto& trip : {Trip{{"chr1", 600, 650}, true}, Trip{{"chr2", 100, 150}, true}, Trip{{"chr2", 100, 150}, false}}) {
            VisualizationPanel panel;
            panel.active_ = true;
            panel.set_bams({{BAM_SEEK_QC_BAM, {}, "A", false}});
            const auto finish = [&panel] {
                panel.pool_.waitForDone();
                posted_results();
            };
            panel.navigate(home);
            panel.request_data();
            finish();
            const auto view = panel.views_[0];
            expect(view && view->total_alignments == 2 && panel.tracks_->reference_base(120) == 'A', "chr1 did not load");

            QSemaphore entered, release;
            panel.pool_.start([&] { entered.release(); release.acquire(); });
            entered.acquire();
            panel.navigate(trip.away);
            if (trip.request) panel.request_data();
            expect(panel.tracks_->reference_base(120) != 'A' || trip.away.contig == home.contig,
                   "chr1 reference bases were shown on chr2");
            panel.navigate(home);
            panel.request_data();
            release.release();
            finish();
            expect(panel.tracks_->bams_[0].view == view, "a late result replaced the reads at the current locus");
            expect(panel.tracks_->reference_base(120) == 'A', "the reference was lost after returning to a loaded locus");
            expect(panel.pending_[0].contig.isEmpty() && panel.reference_pending_.contig.isEmpty(),
                   "a rejected result left its request pending");

            // The rejected range must still load when the user goes back to it.
            panel.navigate(trip.away);
            panel.request_data();
            finish();
            const auto away = panel.tracks_->bams_[0].view;
            expect(away && away != view && away->contig == trip.away.contig.toStdString()
                       && panel.tracks_->reference_base(static_cast<std::int64_t>(trip.away.start) + 10)
                           == (trip.away.contig == "chr2" ? 'C' : 'A'),
                   "a rejected range did not load on the next visit");
        }
        QSettings().remove("visualization/reference_path");
    }

    static void same_named_bams() {
        MainWindow window;
        const auto labels = [&window](const QStringList& paths) {
            window.loaded_bam_paths_ = paths;
            window.loaded_index_paths_ = QStringList(paths.size());
            window.refresh_loaded_bams();
            QStringList result;
            for (const auto& path : paths) result.append(window.bam_label(path));
            return result;
        };
        expect(labels({"/x/a.bam", "/y/b.bam"}) == QStringList({"a.bam", "b.bam"}), "distinct file names gained folders");
        expect(labels({"/p/2023/s/a.bam", "/p/2024/s/a.bam", "/p/b.bam"})
                   == QStringList({"2023/s/a.bam", "2024/s/a.bam", "b.bam"}), "same-named BAMs share a label");
        expect(labels({"/a.bam", "/x/a.bam"}) == QStringList({"/a.bam", "x/a.bam"}), "a BAM at the root shares a label");
        expect(labels({"https://u:p@h.org/1/a.bam?token=secret", "https://h.org/2/a.bam"})
                   == QStringList({"1/a.bam", "2/a.bam"}), "same-named URLs share a label or expose a token");

        const QStringList paths{"/p23/a.bam", "/p24/a.bam"};
        labels(paths);
        for (int i = 0; i < 2; ++i) {
            VariantEvidence e;
            e.query = {"test", "chr1", 9, "A", "G"};
            if (i == 0) e.counts.reference_reads = 2;
            window.last_batch_.results.emplace_back(e);
            window.result_bam_paths_.append(paths[i]);
            window.result_variant_origins_.push_back(VariantOrigin::current);
        }
        window.update_comparison_narrative();
        expect(window.summary_text_->toPlainText().contains("not assessable in p24/a.bam"),
               "the narrative does not say which same-named BAM was unassessable");
    }

    static void card_vafs() {
        VariantCardSample sample;
        sample.state = SampleState::evaluated;
        sample.other_reads = 20;
        sample.molecules_available = true;
        sample.other_molecules = 20;
        VariantCardData data;
        data.samples.push_back(sample);
        VariantCard card(data, false, nullptr);
        const auto& row = card.rows_[0];
        expect(row.read_vaf->text() == "N/A" && row.molecule_vaf->text() == "N/A",
               "OTHER-only evidence showed a measured 0% VAF");
        expect(!row.read_bar->fraction_ && !row.molecule_bar->fraction_, "undefined VAF bars were populated");

        sample.other_reads = sample.other_molecules = 0;
        sample.reference_reads = 10;
        sample.reference_molecules = 5;
        card.set_sample(0, sample);
        expect(row.read_vaf->text() == "0.0%" && row.molecule_vaf->text() == "0.0%",
               "true zero measurements were hidden");
        expect(row.read_bar->fraction_ == 0.0 && row.molecule_bar->fraction_ == 0.0,
               "true zero bars were treated as missing");

        sample.reference_reads = sample.alternate_reads = 1;
        sample.read_vaf = 0.5;
        sample.reference_molecules = 0;
        sample.other_molecules = 1;
        card.set_sample(0, sample);
        expect(row.read_vaf->text() == "50.0%" && row.molecule_vaf->text() == "N/A"
                   && !row.molecule_bar->fraction_, "ambiguous molecules showed a measured 0% VAF");
        sample.reference_reads = sample.alternate_reads = sample.other_molecules = 0;
        card.set_sample(0, sample);
        expect(!row.note->isHidden() && row.read_vaf->isHidden(), "no-coverage card retained a VAF measurement");

        sample.reference_reads = 1;
        sample.caution = "caution";
        card.set_sample(0, sample);
        expect(!row.caution->isHidden() && row.caution->text() == "caution", "a card hid its caution");
        sample.caution.clear();
        card.set_sample(0, sample);
        expect(row.caution->isHidden(), "a card kept an old caution");
    }

    static void table_vafs() {
        MainWindow window;
        for (int i = 0; i < 6; ++i) {
            VariantEvidence e;
            e.minimum_base_quality = 17;
            e.query = {"test", "chr1", i, "A", "G"};
            e.molecule_counts_available = true;
            if (i == 1) e.counts.other_reads = e.counts.other_molecules = 20;
            if (i == 2) {
                e.counts.reference_reads = 10;
                e.counts.reference_molecules = 5;
            }
            if (i == 3) {
                e.counts.reference_reads = e.counts.alternate_reads = 1;
                e.counts.other_molecules = 1;
            }
            if (i == 4) {
                e.counts.reference_reads = 1;
                e.counts.other_reads = 129;
            }
            if (i == 5) {
                e.counts.reference_reads = 10;
                e.counts.alternate_reads_outside_vaf = 7;
            }
            window.last_batch_.results.emplace_back(e);
            window.result_bam_paths_.append("test.bam");
            window.result_variant_origins_.push_back(VariantOrigin::current);
        }
        window.render_results();
        const auto* table = window.result_tables_.front();
        expect(table->rowCount() == 6, "sample table lost evidence rows");
        for (int row : {0, 1}) {
            expect(table->item(row, 2)->text() == "No informative evidence"
                       && table->item(row, 5)->text() == "N/A" && table->item(row, 8)->text() == "N/A",
                   "unassessable table row showed Not detected or a 0% VAF");
        }
        expect(table->item(2, 2)->text() == "Not detected" && table->item(2, 5)->text().startsWith("0.0"),
               "REF-supported zero evidence was not preserved in the table");
        expect(table->item(3, 2)->text() == "Present" && table->item(3, 8)->text() == "N/A",
               "ambiguous molecules showed a measured molecule VAF in the table");
        expect(table->item(4, 2)->text() == "Check REF" && table->item(4, 2)->toolTip().contains("129 of 130 reads match neither"),
               "reads that match neither allele passed for absence of the variant");
        expect(table->item(5, 2)->text() == "Present, not in VAF", "ALT reads outside VAF looked like a measured 0%");
        // The cutoff is the one the evidence was counted with, whatever the settings say now.
        window.minimum_baseq_->setText("35");
        window.render_results();
        expect(window.result_tables_.front()->item(2, 1)->toolTip().contains("below baseQ 17"), "a tooltip named another baseQ cutoff");
        window.molecule_tag_->setText("xm");
        expect(window.filters().molecule_tag == "xm", "a lower-case BAM tag was changed");
    }

    static void viewer_vafs() {
        VisualizationPanel panel;
        panel.set_bams({{"test.bam", {}, "sample", false}});
        ViewerVariant variant;
        variant.query = {"test", "chr1", 109, "A", "G"};
        ViewerEvidence e;
        e.other = 20;
        e.molecules_available = true;
        variant.evidence.insert("test.bam", e);
        panel.set_variant_sets({{"entered", "Entered", {}, 0, {variant}}}, true);
        expect(panel.variants_->topLevelItem(0)->child(0)->text(2) == "N/A", "viewer list showed undefined VAF as 0%");
        panel.active_key_ = VisualizationPanel::variant_key(variant.query);
        panel.update_evidence_strip();
        expect(panel.evidence_strip_->text().contains("read VAF N/A")
                   && panel.evidence_strip_->text().contains("molecules 0/0 · N/A"),
               "viewer evidence strip showed undefined VAF as 0%");
        variant.evidence["test.bam"].reference = variant.evidence["test.bam"].depth = 10;
        panel.set_variant_sets({{"entered", "Entered", {}, 0, {variant}}}, true);
        expect(panel.variants_->topLevelItem(0)->child(0)->text(2) == "0.0%", "viewer list hid a genuine zero VAF");
    }

    static void finish(MainWindow& window) {
        // busy() turns false when the worker ends, just before the window is told.
        // The window unlocks this button only while handling the finished work.
        const auto pending = [&] {
            return window.busy() || !window.load_bams_button_->isEnabled() || !window.queued_receiver_bams_.isEmpty();
        };
        QElapsedTimer timer;
        timer.start();
        do QCoreApplication::processEvents(QEventLoop::AllEvents, 20); while (pending() && timer.elapsed() < 10000);
        QCoreApplication::processEvents();
        expect(!pending(), "a BAM or calculation did not finish");
    }

    static void disease_panel_build() {
        MainWindow window;
        window.start_bam_preparation({BAM_SEEK_PANEL_GRCH37_BAM, BAM_SEEK_PANEL_GRCH38_BAM}, true);
        finish(window);
        expect(window.loaded_engines_.size() == 2, "the build-check fixtures did not load");
        if (window.loaded_engines_.size() != 2) return;

        const VariantQuery hotspot{"JAK2", "9", 5073769, "G", "T"};
        const auto check_panel = [&] {
            window.run_disease_panel();
            finish(window);
            expect(!window.disease_panel_result_bam_paths_.contains(BAM_SEEK_PANEL_GRCH38_BAM),
                   "the panel returned evidence from a GRCh38 BAM");
            const auto failure = window.disease_panel_failures_.value(VisualizationPanel::variant_key(hotspot)
                                                                      + '\t' + BAM_SEEK_PANEL_GRCH38_BAM);
            expect(failure.contains("GRCh37/hg19") && failure.contains("138394717"),
                   "the rejected BAM did not get a genome-build explanation");
            for (std::size_t i = 0; i < window.disease_panel_results_.size(); ++i) {
                const auto& evidence = window.disease_panel_results_[i];
                if (evidence.query.position == hotspot.position && evidence.counts.alternate_reads == 1
                    && window.disease_panel_result_bam_paths_[static_cast<qsizetype>(i)] == BAM_SEEK_PANEL_GRCH37_BAM) return;
            }
            expect(false, "rejecting the GRCh38 BAM blocked the valid GRCh37 hotspot result");
        };
        check_panel();
        expect(!window.evidence_cache_.contains(BAM_SEEK_PANEL_GRCH38_BAM), "the panel queried the GRCh38 BAM");

        // A custom query runs in either BAM and caches the ALT evidence at the panel coordinate.
        window.current_query_text_->setPlainText("9 5073770 G T");
        window.run_queries();
        finish(window);
        expect(window.evidence_cache_.contains(BAM_SEEK_PANEL_GRCH38_BAM), "the GRCh38 variant did not reach the cache");
        expect(window.last_batch_.results.size() == 2, "the build guard blocked an entered-variant query");
        check_panel();

        auto& panel = *window.visualization_;
        panel.active_ = true;
        panel.reference_loaded_ = {"9", 0, 10000000, {}, panel.reference_uri()};
        const auto load = [&] {
            panel.request_data();
            panel.pool_.waitForDone();
            posted_results();
        };
        // Populate a custom track at exactly the same coordinates first.
        panel.show_variant(hotspot, "entered", BAM_SEEK_PANEL_GRCH38_BAM);
        load();
        expect(panel.tracks_->bams_[1].view != nullptr, "custom queries should allow the GRCh38 track");
        panel.reference_loaded_ = {"9", 0, 10000000, {}, panel.reference_uri()};
        panel.show_variant(hotspot, "panel:7", BAM_SEEK_PANEL_GRCH38_BAM);
        load();
        expect(panel.tracks_->bams_[0].view && !panel.tracks_->bams_[1].view && !panel.views_[1]
               && panel.tracks_->bams_[1].message.contains("GRCh37") && panel.histogram_->describe(5073769).isEmpty()
               && panel.histogram_->message_.contains("GRCh37") && panel.evidence_strip_->text().contains("GRCh37"),
               "the disease viewer showed the rejected build or hid its explanation");
        panel.set_selector_->setCurrentIndex(0);
        load();
        expect(panel.tracks_->bams_[1].view != nullptr, "returning to custom queries did not restore the track");
        // Leave a custom completion queued as we enter a panel via the selector.
        panel.loaded_[1] = {};
        panel.request_data();
        panel.pool_.waitForDone();
        panel.set_selector_->setCurrentIndex(panel.set_selector_->findData("panel:7"));
        posted_results();
        expect(!panel.tracks_->bams_[1].view && !panel.views_[1], "a late custom result bypassed the build guard");
    }

    static void receiver_and_no_call() {
        MainWindow window;
        window.enqueue_received_bams({BAM_SEEK_QC_BAM});
        finish(window);
        window.current_query_text_->setPlainText("chr1 110 A T");
        window.run_queries();
        finish(window);
        const auto summary = [&] { return window.summary_text_->toPlainText(); };
        expect(summary().contains("every historical sample"), "expected REF-only initial evidence");
        window.enqueue_received_bams({BAM_SEEK_VIEWER_B_BAM});
        finish(window);
        expect(summary().contains("not assessable in viewer_b.bam") && !summary().contains("every historical sample"),
               "an untested historical sample was reported as negative");
        window.run_queries();
        finish(window);
        expect(summary().contains("1/1 consensus reads"), "rerun did not include the new sample");
        window.set_no_call({"first", "chr1", 109, "A", "T"}, true);
        window.current_query_text_->setPlainText("1 109 AA AT");
        window.run_queries();
        finish(window);
        const VariantQuery padded{"padded", "1", 108, "AA", "AT"};
        expect(window.is_no_call(padded) && !summary().contains("1/1 consensus reads")
               && window.phasing_choices_.empty() && window.visualization_->sets_.front().variants.isEmpty(),
               "changing shared padding or chromosome prefix lost NOCALL");
        window.set_no_call(padded, false);
        expect(summary().contains("1/1 consensus reads") && window.phasing_choices_.size() == 1,
               "NOCALL could not be cleared from a padded spelling");

        // "Add BAMs" does not rewrite the narrative when no BAM opens, so NOCALL must do it.
        QSemaphore release;
        window.clear_bam_input_after_load_ = true;
        window.bam_load_watcher_.setFuture(QtConcurrent::run([&release] {
            release.acquire();
            return decltype(window.bam_load_watcher_.result()){};
        }));
        window.set_no_call(padded, true);
        expect(window.busy() && !summary().contains("1/1 consensus reads"),
               "NOCALL during a BAM load left the variant in the narrative");
        release.release();
        finish(window);
        expect(!summary().contains("1/1 consensus reads"), "a BAM load that added nothing restored a NOCALL variant");
    }

    static void changed_sources() {
        MainWindow window;
        const auto note = [&window](const int bam) {
            return window.variant_results_view_->findChild<VariantCard*>()->rows_[static_cast<std::size_t>(bam)].sample.note;
        };
        window.enqueue_received_bams({BAM_SEEK_QC_BAM});
        finish(window);
        window.loaded_bams_->item(0)->setCheckState(Qt::Checked);
        window.current_query_text_->setPlainText("chr1 110 A T");
        window.run_queries();
        finish(window);
        expect(window.last_batch_.results.size() == 1, "the entered variant was not evaluated");

        // IGV can send another BAM at any time; finished results must survive it.
        window.phase_results_.emplace_back();
        window.phase_result_bam_paths_.append(BAM_SEEK_QC_BAM);
        window.enqueue_received_bams({BAM_SEEK_VIEWER_B_BAM});
        finish(window);
        expect(window.loaded_bam_paths_.size() == 2, "the BAM sent by IGV was not added");
        expect(window.last_batch_.results.size() == 1 && window.phase_results_.size() == 1,
               "a BAM sent by IGV cleared finished results");
        window.phase_results_.clear();
        window.phase_result_bam_paths_.clear();

        // A skip names the BAM it was based on, also once another BAM is current.
        window.skip_historical_->setChecked(true);
        window.run_queries();
        finish(window);
        window.loaded_bams_->item(1)->setCheckState(Qt::Checked);
        expect(note(0).startsWith("Skipped: qc_fail.bam, the current BAM of this run, has 0/2 ALT reads"),
               "a skipped lookup showed another BAM's counts as its own");
        window.loaded_bams_->item(0)->setCheckState(Qt::Checked);
        expect(window.summary_text_->toPlainText().contains("Not looked up in previous samples"),
               "the narrative did not mention skipped lookups");

        // A panel hotspot need not be among the entered variants.
        window.select_external_variant({"hotspot", "9", 5073769, "G", "T"});
        expect(window.external_variant_selector_->currentText().contains("5073770")
                   && window.external_variant_identifier_->text().contains("5073770"),
               "External resources opened a variant other than the one clicked");
        window.select_external_variant({"entered", "chr1", 109, "A", "T"});
        expect(window.external_variant_selector_->currentIndex() == 0
                   && window.external_variant_identifier_->text().contains("110"),
               "External resources did not return to the entered variant");
    }

    // Editing the variants must not leave a summary or a phase that is no longer about them.
    static void edited_variants() {
        MainWindow window;
        window.enqueue_received_bams({BAM_SEEK_QC_BAM, BAM_SEEK_VIEWER_B_BAM});
        finish(window);
        const QString first = "chr1 110 A T", second = "chr1 112 A G", third = "chr1 114 A C";
        window.current_query_text_->setPlainText(first);
        window.run_queries();
        finish(window);
        const auto summary = window.summary_text_->toPlainText();
        const auto current = [&] {
            return window.summary_text_->toPlainText() == summary && window.copy_summary_button_->isEnabled();
        };
        const auto outdated = [&] {
            return window.summary_text_->toPlainText().contains("Click Calculate VAFs") && !window.copy_summary_button_->isEnabled();
        };
        expect(summary.contains("1/1 consensus reads") && current(), "no summary was written to begin with");
        window.current_query_text_->setPlainText(first + '\n' + second);
        expect(outdated(), "adding a variant left the old summary to copy");
        window.current_query_text_->setPlainText("  " + first + "\n\n");
        expect(current(), "an edit that changes no variant removed the summary");
        window.current_query_text_->clear();
        expect(outdated(), "clearing the variants left the old summary to copy");
        window.historical_query_text_->setPlainText(first);
        expect(outdated(), "moving a variant to the other list left the old summary to copy");
        window.historical_query_text_->clear();
        window.current_query_text_->setPlainText(first);
        expect(current(), "undoing an edit did not restore the summary");

        window.current_query_text_->setPlainText(first + '\n' + second + '\n' + third);
        for (const auto& choice : window.phasing_choices_) choice.box->setChecked(true);
        window.run_phasing();
        finish(window);
        const auto shown = [](const QTableWidget* table) {
            int rows = 0;
            for (int row = 0; row < table->rowCount(); ++row) rows += table->isRowHidden(row) ? 0 : 1;
            return rows;
        };
        const auto pairs = [&](const int expected) {
            return shown(window.phasing_matrix_) == expected && shown(window.phasing_results_) == expected * 2
                && window.phasing_results_section_->isHidden() == (expected == 0)
                && window.phasing_empty_label_->isHidden() == (expected > 0)
                && (expected == 0 || window.phasing_summary_->text().startsWith(QString::number(expected) + " pair(s) in 2 BAM(s)"));
        };
        expect(window.phasing_choices_.size() == 3 && pairs(3), "the phasing run did not show its three pairs");
        window.phasing_choices_[2].box->setChecked(false);
        expect(pairs(1), "unchecking a variant left its pairs in the phasing results");
        window.phasing_choices_[2].box->setChecked(true);
        expect(pairs(3), "checking the variant again did not restore its pairs");
        window.current_query_text_->setPlainText(second + '\n' + third);
        expect(pairs(1), "removing a variant left its pairs in the phasing results");
        window.current_query_text_->setPlainText(second);
        expect(pairs(0), "a single variant still had phasing results");
        window.current_query_text_->setPlainText(first + '\n' + second + "\nchr1 116 A C");
        for (const auto& choice : window.phasing_choices_) choice.box->setChecked(true);
        expect(pairs(1) && window.phasing_summary_->text().contains("2 checked pair(s) have no result yet"),
               "pairs that were not phased were not pointed out");
    }

    // Results of earlier settings stay on screen, with a note, and the note goes when the change is undone.
    static void changed_settings() {
        MainWindow window;
        window.start_bam_preparation({BAM_SEEK_QC_BAM}, true);
        finish(window);
        window.current_query_text_->setPlainText("chr1 110 A T\nchr1 112 A G");
        window.run_queries();
        finish(window);
        window.run_disease_panel();
        finish(window);
        for (const auto& choice : window.phasing_choices_) choice.box->setChecked(true);
        window.run_phasing();
        finish(window);
        const auto summary = window.summary_text_->toPlainText();
        const auto viewer_note = [&](const int set) {
            window.update_viewer_state();
            return window.visualization_->sets_[set].note.contains("earlier settings");
        };
        // Which results carry a note: VAFs, disease panel, phasing.
        const auto noted = [&](const bool vafs, const bool panel, const bool phasing) {
            return window.results_outdated_label_->isHidden() != vafs && window.disease_panel_outdated_label_->isHidden() != panel
                && window.phasing_outdated_label_->isHidden() != phasing && viewer_note(0) == vafs && viewer_note(1) == panel
                && window.copy_summary_button_->isEnabled() != vafs && (window.summary_text_->toPlainText() == summary) != vafs;
        };
        expect(!summary.isEmpty() && noted(false, false, false), "results of the current settings were called outdated");

        for (auto* box : {window.minimum_mapq_, window.minimum_baseq_}) {
            const auto before = box->text();
            box->setText("37");
            expect(noted(true, true, true), "results of another quality cutoff had no note");
            box->setText(before);
            expect(noted(false, false, false), "undoing a quality cutoff did not remove the notes");
        }
        for (auto* box : {window.include_duplicates_, window.include_secondary_, window.include_supplementary_}) {
            box->toggle();
            expect(noted(true, true, true), "results of other alignment flags had no note");
            box->toggle();
            expect(noted(false, false, false), "undoing an alignment flag did not remove the notes");
        }
        window.minimum_phasing_support_->setText("3");
        expect(noted(false, false, true), "a phasing setting did not mark the phasing results alone");
        window.phasing_choices_[0].box->setChecked(false);
        expect(noted(false, false, false), "the phasing note stayed without phasing results");
        window.phasing_choices_[0].box->setChecked(true);
        expect(noted(false, false, true), "the phasing note did not come back with the results");
        window.minimum_phasing_support_->setText("2");

        // The tag counts only while a specific tag is selected.
        window.molecule_tag_->setText("RX");
        expect(noted(false, false, false), "an unused molecule tag marked the results");
        window.molecule_mode_->setCurrentIndex(window.molecule_mode_->findData(static_cast<int>(MoleculeMode::selected_tag)));
        expect(noted(true, true, true), "results of another molecule grouping had no note");
        window.run_queries();
        finish(window);
        expect(noted(false, true, true), "calculating again did not clear the note of the VAFs alone");
        window.molecule_tag_->setText("MI");
        expect(!window.results_outdated_label_->isHidden(), "results of another molecule tag had no note");

        // A setting can change while a calculation with the earlier one is still running.
        window.run_queries();
        expect(window.results_outdated_label_->isHidden(), "the note stayed while the results were being replaced");
        window.minimum_baseq_->setText("31");
        finish(window);
        expect(!window.results_outdated_label_->isHidden() && !window.copy_summary_button_->isEnabled(),
               "a setting changed during the calculation went unnoticed");
        window.minimum_baseq_->setText("20");
        expect(window.results_outdated_label_->isHidden(), "the results were not tied to the settings they were started with");

        // The cards and tables of an edited variant list carry the note too.
        window.current_query_text_->setPlainText("chr1 110 A T");
        expect(window.results_outdated_label_->text().startsWith("The variant lists were changed"),
               "results of an edited variant list had no note");
        window.minimum_baseq_->setText("31");
        expect(window.results_outdated_label_->text().startsWith("The variant lists and the settings were changed"),
               "the note did not name both changes");
        window.clear_loaded_bams();
        expect(window.results_outdated_label_->isHidden() && window.disease_panel_outdated_label_->isHidden()
               && window.phasing_outdated_label_->isHidden(), "a note stayed after the results were cleared");
        window.minimum_baseq_->setText("20");
        window.molecule_mode_->setCurrentIndex(0);
        window.save_analysis_settings();
    }

    // One file under several paths is one sample, whether typed, dropped or sent by IGV.
    static void repeated_bam() {
        const QString bam = BAM_SEEK_QC_BAM;
        const QFileInfo file(bam);
        QTemporaryDir folder;
        const auto link = folder.filePath("linked.bam");
        expect(folder.isValid() && QFile::link(bam, link) && QFile::link(bam + ".bai", link + ".bai"), "could not link the test BAM");
        const QStringList spellings{bam, file.path() + "/./" + file.fileName(),
                                    file.path() + "/../" + file.dir().dirName() + '/' + file.fileName(), link};
        MainWindow window;
        window.enqueue_received_bams(spellings);
        finish(window);
        expect(window.loaded_bam_paths_ == QStringList{bam}, "IGV could add one BAM under several paths");
        window.loaded_bams_->item(0)->setCheckState(Qt::Checked);
        for (const auto& spelling : spellings) {
            QString warning;
            QTimer::singleShot(0, [&warning] {
                if (auto* box = qobject_cast<QMessageBox*>(QApplication::activeModalWidget())) {
                    warning = box->text();
                    box->reject();
                }
            });
            window.start_bam_preparation({spelling}, true);
            expect(warning.contains("already in the BAM panel"), "adding the same BAM again gave no explanation");
        }
        expect(!window.busy() && window.loaded_bam_paths_ == QStringList{bam}, "one BAM could be both current and historical");
        window.enqueue_received_bams({BAM_SEEK_VIEWER_B_BAM});
        finish(window);
        expect(window.loaded_bam_paths_.size() == 2, "another BAM was taken for the same file");
    }

    // WCAG contrast of two colors, 1 (the same) to 21 (black on white).
    static double contrast(const QColor& first, const QColor& second) {
        const auto luminance = [](const QColor& color) {
            const auto linear = [](const double value) { return value <= 0.04045 ? value / 12.92 : std::pow((value + 0.055) / 1.055, 2.4); };
            return 0.2126 * linear(color.redF()) + 0.7152 * linear(color.greenF()) + 0.0722 * linear(color.blueF());
        };
        const double a = luminance(first), b = luminance(second);
        return (std::max(a, b) + 0.05) / (std::min(a, b) + 0.05);
    }

    // The colors of the text drawn in an area and of its background: the commonest color, and the one that
    // stands out most from it. The image has three pixels per point, so letters have pixels of their full color.
    static std::pair<QColor, QColor> drawn_colors(const QImage& image, const QRect& area) {
        const QRect pixels = QRect(area.topLeft() * 3, area.size() * 3).intersected(image.rect());
        QHash<QRgb, int> counts;
        for (int y = pixels.top(); y <= pixels.bottom(); ++y) {
            const auto* line = reinterpret_cast<const QRgb*>(image.constScanLine(y));
            for (int x = pixels.left(), start = x; x <= pixels.right(); ++x) {
                if (x < pixels.right() && line[x + 1] == line[x]) continue;
                counts[line[x] | 0xff000000] += x + 1 - start;
                start = x + 1;
            }
        }
        QRgb common = 0;
        for (auto item = counts.cbegin(); item != counts.cend(); ++item) if (item.value() > counts.value(common)) common = item.key();
        QColor text(common);
        for (auto item = counts.cbegin(); item != counts.cend(); ++item) {
            if (item.value() >= 6 && contrast(QColor(item.key()), QColor(common)) > contrast(text, QColor(common))) text = QColor(item.key());
        }
        return {text, QColor(common)};
    }

    // Checks every text in a widget, as drawn: 4.5 or more, or 3 where it is disabled or dimmed on purpose.
    static void check_contrast(QWidget* root, const QString& place, const QSet<QString>& no_calls = {}) {
        QImage image(root->size() * 3, QImage::Format_RGB32);
        image.setDevicePixelRatio(3);
        image.fill(Qt::magenta);
        root->render(&image);
        int texts = 0;
        const auto check = [&](const QWidget* widget, const QRect& area, const QString& text, const bool dimmed) {
            if (text.trimmed().isEmpty() || area.width() < 4 || area.height() < 4) return;
            const QRect place_in_root(widget->mapTo(root, area.topLeft()), area.size());
            QRect visible = place_in_root;
            for (auto* parent = widget; parent != root; parent = parent->parentWidget()) {
                visible &= QRect(parent->mapTo(root, QPoint()), parent->size());
            }
            if (visible != place_in_root) return;  // Scrolled out of view, or partly.
            const auto drawn = drawn_colors(image, place_in_root);
            ++texts;
            double found = contrast(drawn.first, drawn.second);
            // Parts of a text with a color of their own. The colored squares of a legend are not read.
            static const QRegularExpression part("color:(#[0-9a-f]{6})'>(.)");
            for (auto match = part.globalMatch(text); match.hasNext();) {
                const auto found_part = match.next();
                const double own = contrast(QColor(found_part.captured(1)), drawn.second);
                found = std::min(found, found_part.captured(2) == QChar(0x25A0) && own >= 3.0 ? found : own);
            }
            if (found >= (dimmed ? 3.0 : 4.5)) return;
            std::cerr << "FAIL: contrast " << found << " in " << (place + ": " + widget->metaObject()->className() + " \""
                + text.left(50)).toStdString() << "\"\n";
            ++failures;
        };
        const auto dimmed = [&](const QWidget* widget) {
            for (; widget != nullptr && widget != root; widget = widget->parentWidget()) if (widget->graphicsEffect() != nullptr) return true;
            return false;
        };
        auto widgets = root->findChildren<QWidget*>();
        widgets.prepend(root);
        for (auto* widget : widgets) {
            if (widget != root && !widget->isVisibleTo(root)) continue;
            const auto inner = widget->rect().adjusted(5, 4, -5, -4);
            const bool faint = !widget->isEnabled() || dimmed(widget);
            if (auto* label = qobject_cast<QLabel*>(widget)) {
                check(label, label->rect().adjusted(2, 2, -2, -2), label->text(), faint);
            } else if (auto* button = qobject_cast<QAbstractButton*>(widget)) {
                const bool box = qobject_cast<QCheckBox*>(widget) != nullptr;
                check(button, box ? widget->rect().adjusted(20, 1, -1, -1) : inner, button->text(), faint);
                if (box) check(button, QRect(0, 0, 18, button->height()), "its box", true);
            } else if (auto* line = qobject_cast<QLineEdit*>(widget)) {
                check(line, inner, line->text().isEmpty() ? line->placeholderText() : line->text(), faint);
            } else if (auto* combo = qobject_cast<QComboBox*>(widget)) {
                check(combo, inner.adjusted(0, 0, -24, 0), combo->currentText(), faint);
            } else if (auto* text = qobject_cast<QPlainTextEdit*>(widget)) {
                check(text->viewport(), text->viewport()->rect(), text->toPlainText().isEmpty() ? text->placeholderText() : text->toPlainText(), faint);
            } else if (auto* tabs = qobject_cast<QTabBar*>(widget)) {
                for (int i = 0; i < tabs->count(); ++i) check(tabs, tabs->tabRect(i).adjusted(4, 4, -4, -5), tabs->tabText(i), false);
            } else if (auto* header = qobject_cast<QHeaderView*>(widget)) {
                for (int i = 0; i < header->count() && header->orientation() == Qt::Horizontal; ++i) {
                    check(header->viewport(), QRect(header->sectionViewportPosition(i) + 3, 3, header->sectionSize(i) - 6, header->height() - 6),
                          header->model()->headerData(i, Qt::Horizontal).toString(), false);
                }
            } else if (auto* view = qobject_cast<QAbstractItemView*>(widget)) {
                const std::function<void(const QModelIndex&)> rows = [&](const QModelIndex& parent) {
                    for (int row = 0; row < view->model()->rowCount(parent); ++row) {
                        for (int column = 0; column < view->model()->columnCount(parent); ++column) {
                            const auto index = view->model()->index(row, column, parent);
                            const auto area = view->visualRect(index).intersected(view->viewport()->rect());
                            const bool box = index.data(Qt::CheckStateRole).isValid();
                            check(view->viewport(), area.adjusted(box ? 30 : 3, 3, -3, -3), index.data().toString(),
                                  faint || no_calls.contains(index.siblingAtColumn(1).data(Qt::UserRole).toString()));
                            if (box) check(view->viewport(), QRect(area.left(), area.top(), 28, area.height()), "its box", true);
                        }
                        rows(view->model()->index(row, 0, parent));
                    }
                };
                rows({});
            }
        }
        expect(texts > 0, "a page without text was checked for contrast");
    }

    // Every text stays readable in both themes, whatever the colors of the system are.
    static void readable_themes() {
        const auto system_palette = QApplication::palette();
        for (const bool dark_system : {false, true}) {
            for (const bool dark : {false, true}) {
                QPalette palette(dark_system ? QColor(50, 50, 50) : QColor(236, 236, 236));
                palette.setColor(QPalette::Base, dark_system ? QColor(30, 30, 30) : QColor(Qt::white));
                palette.setColor(QPalette::Text, dark_system ? QColor(Qt::white) : QColor(Qt::black));
                QApplication::setPalette(palette);
                readable_theme(dark, QString("%1 theme on a %2 system").arg(dark ? "dark" : "light", dark_system ? "dark" : "light"));
            }
        }
        QApplication::setPalette(system_palette);
        QSettings().remove("appearance/dark_mode");
    }

    static void readable_theme(const bool dark, const QString& theme) {
        MainWindow window;
        window.resize(1440, 980);
        if (window.dark_mode_ != dark) window.toggle_theme();
        const auto page = [&](const int tab) {
            QWidget* shown = window.tabs_->widget(tab);
            if (auto* area = qobject_cast<QScrollArea*>(shown)) shown = area->widget();
            return shown;
        };
        const auto check_tabs = [&](const QString& state) {
            for (int tab = 0; tab < window.tabs_->count(); ++tab) {
                {
                    // Without the signal, the Visualization tab loads nothing from the network.
                    const QSignalBlocker blocker(window.tabs_);
                    window.tabs_->setCurrentIndex(tab);
                }
                for (int pass = 0; pass < 4; ++pass) QCoreApplication::processEvents();  // Lets the layout settle.
                check_contrast(page(tab), theme + ", " + window.tabs_->tabText(tab) + state, window.no_call_keys_);
            }
        };
        window.show();
        check_tabs(" when empty");
        check_contrast(window.tabs_->tabBar(), theme + ", tabs");

        window.start_bam_preparation({BAM_SEEK_QC_BAM, BAM_SEEK_VIEWER_B_BAM, BAM_SEEK_PANEL_GRCH37_BAM}, true);
        finish(window);
        window.loaded_bams_->item(0)->setCheckState(Qt::Checked);
        window.skip_historical_->setChecked(false);
        window.current_query_text_->setPlainText("GENE1 missense c.10A>T p.K4N chr1:110 A>T\nchr1 112 A G\nchr1 116 A C");
        window.historical_query_text_->setPlainText("chr1 112 A G\nchr1 114 A C");
        window.run_queries();
        finish(window);
        window.run_disease_panel();
        finish(window);
        window.phasing_include_local_->setChecked(true);
        for (const auto& choice : window.phasing_choices_) choice.box->setChecked(true);
        window.run_phasing();
        finish(window);
        window.append_received_command("/load?file=sample.bam");
        window.update_viewer_state();
        window.visualization_->position_info_->setText("chr1:110  REF=A  A:1");
        window.visualization_->hover_label_->setText("chr1:110");
        check_tabs(" with results");

        // Tables, dimmed NOCALL results, selected rows, notes on outdated results, and disabled controls.
        window.results_by_sample_button_->setChecked(true);
        window.set_no_call(window.result_variants_.back().query, true);
        window.minimum_baseq_->setText("30");
        window.visualization_->set_selector_->setCurrentIndex(1);
        window.update_viewer_state();
        for (auto* view : window.findChildren<QAbstractItemView*>()) view->setCurrentIndex(view->model()->index(0, 0));
        window.loaded_bams_->item(0)->setSelected(true);
        check_tabs(" with selected and outdated results");
        window.results_by_variant_button_->setChecked(true);
        window.set_run_controls_enabled(false);
        check_tabs(" during a run");
        window.set_run_controls_enabled(true);

        const auto& viewer = *window.visualization_;
        QList<QWidget*> toolbar{viewer.back_button_, viewer.forward_button_, viewer.locus_edit_, viewer.squished_button_,
                                viewer.expanded_button_, viewer.first_of_pair_button_, viewer.read_strand_button_, viewer.reference_button_};
        for (auto* button : viewer.findChildren<QPushButton*>("CompactButton")) if (!toolbar.contains(button)) toolbar.append(button);
        for (const auto* first : toolbar) {
            for (const auto* second : toolbar) {
                expect(first == second || !first->geometry().intersects(second->geometry()), "controls of the viewer cover each other");
            }
        }

        // What opens outside the window takes its colors too.
        QMessageBox box(QMessageBox::Information, "Title", "A message", QMessageBox::Ok | QMessageBox::Cancel, &window);
        box.show();
        QCoreApplication::processEvents();
        check_contrast(&box, theme + ", message");
        auto* menu = window.visualization_->reference_button_->menu();
        menu->popup({});
        QCoreApplication::processEvents();
        QImage image(menu->size() * 3, QImage::Format_RGB32);
        image.setDevicePixelRatio(3);
        menu->render(&image);
        for (auto* action : menu->actions()) {
            const auto drawn = drawn_colors(image, menu->actionGeometry(action).adjusted(3, 3, -3, -3));
            expect(contrast(drawn.first, drawn.second) >= 4.5, "the reference menu is hard to read");
        }
        menu->close();
        for (auto* combo : {window.molecule_mode_, window.visualization_->set_selector_}) {
            combo->showPopup();
            QCoreApplication::processEvents();
            check_contrast(combo->view(), theme + ", list of choices");
            combo->hidePopup();
        }
    }
};

}  // namespace bamseek

int main(int argc, char** argv) {
    QApplication app(argc, argv);
    QTemporaryDir settings;
    if (!settings.isValid()) return EXIT_FAILURE;
    QCoreApplication::setOrganizationName("BAM Seek regression tests");
    QCoreApplication::setApplicationName("GUI regression tests");
    QSettings::setDefaultFormat(QSettings::IniFormat);
    QSettings::setPath(QSettings::IniFormat, QSettings::UserScope, settings.path());
    QSettings::setPath(QSettings::IniFormat, QSettings::SystemScope, settings.path());
    QSettings().setValue("receiver/enabled", false);
    bamseek::GuiRegressionTests::replaced_bam();
    bamseek::GuiRegressionTests::chromosome_navigation();
    bamseek::GuiRegressionTests::late_results();
    bamseek::GuiRegressionTests::same_named_bams();
    bamseek::GuiRegressionTests::card_vafs();
    bamseek::GuiRegressionTests::table_vafs();
    bamseek::GuiRegressionTests::viewer_vafs();
    bamseek::GuiRegressionTests::disease_panel_build();
    bamseek::GuiRegressionTests::changed_sources();
    bamseek::GuiRegressionTests::receiver_and_no_call();
    bamseek::GuiRegressionTests::edited_variants();
    bamseek::GuiRegressionTests::changed_settings();
    bamseek::GuiRegressionTests::repeated_bam();
    bamseek::GuiRegressionTests::readable_themes();
    if (bamseek::GuiRegressionTests::failures != 0) return EXIT_FAILURE;
    std::cout << "GUI regression tests passed\n";
    return EXIT_SUCCESS;
}
