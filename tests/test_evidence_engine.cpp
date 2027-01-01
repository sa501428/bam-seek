#include <bamseek/evidence.hpp>

#include <cstdlib>
#include <cmath>
#include <iostream>

namespace {

bool qc_failed_reads_are_excluded() {
    bamseek::EvidenceEngine engine({.uri = BAM_SEEK_QC_BAM});
    const bamseek::VariantQuery first{"first", "chr1", 109, "A", "G"};
    const bamseek::VariantQuery second{"second", "chr1", 119, "A", "T"};
    for (const bool include_optional_flags : {false, true}) {
        bamseek::FilterSettings filters;
        filters.include_duplicates = filters.include_secondary = filters.include_supplementary = include_optional_flags;
        const auto batch = engine.evaluate({first}, filters);
        if (!batch.errors.empty() || batch.results.size() != 1) return false;
        const auto& evidence = std::get<bamseek::VariantEvidence>(batch.results.front());
        const auto phase = engine.phase_pair(first, second, filters);
        const auto bases = engine.base_counts("chr1", 100, 150, filters);
        const auto view = engine.alignment_view("chr1", 100, 150, filters);
        const auto pileup = engine.pileup(first, filters);
        if (evidence.counts.reference_reads != 2 || evidence.counts.alternate_reads != 0
            || evidence.filtered_alignments != 2 || evidence.counts.reference_molecules != 2
            || evidence.counts.alternate_molecules != 0
            || phase.classification != bamseek::PhaseClassification::indeterminate
            || phase.counts.alternate_alternate != 0 || phase.counts.reference_reference != 2
            || bases.a[9] != 2 || bases.g[9] != 0
            || view.alignments.size() != 2 || view.coverage.g[9] != 0 || view.filtered.g[9] != 0
            || view.coverage.a != view.filtered.a || pileup.alignments.size() != 2) {
            std::cerr << "QC-failed reads affected VAF, phase, or viewer evidence\n";
            return false;
        }
    }
    return true;
}

}  // namespace

int main() {
    if (!qc_failed_reads_are_excluded()) return EXIT_FAILURE;
    bamseek::EvidenceEngine engine({.uri = BAM_SEEK_TEST_BAM, .reference_uri = BAM_SEEK_TEST_REFERENCE});
    bamseek::FilterSettings filters;
    if (filters.molecule_mode != bamseek::MoleculeMode::raw_reads) {
        std::cerr << "Paired-fragment grouping without a UMI must be the default\n";
        return EXIT_FAILURE;
    }
    filters.minimum_mapping_quality = 0;
    filters.minimum_base_quality = 0;
    filters.molecule_mode = bamseek::MoleculeMode::raw_reads;

    bamseek::VariantQuery variant{"chr1:3 G>A", "chr1", 2, "G", "A"};
    const auto batch = engine.evaluate({variant}, filters);
    if (!batch.errors.empty() || batch.results.size() != 1) return EXIT_FAILURE;
    const auto& evidence = std::get<bamseek::VariantEvidence>(batch.results.front());
    if (evidence.counts.reference_reads != 1 || evidence.counts.alternate_reads != 0 || evidence.counts.depth() != 1) {
        std::cerr << "Unexpected targeted evidence counts: ref=" << evidence.counts.reference_reads
                  << " alt=" << evidence.counts.alternate_reads << " other=" << evidence.counts.other_reads
                  << " depth=" << evidence.counts.depth() << " reads=" << evidence.reads.size() << '\n';
        return EXIT_FAILURE;
    }

    const auto pileup = engine.pileup(variant, filters, 2);
    if (!pileup.has_reference || pileup.alignments.size() != 1 || pileup.reference_bases != "ACGTA") {
        std::cerr << "Unexpected pileup data\n";
        return EXIT_FAILURE;
    }

    bamseek::RegionQuery region{"chr1:1-12", {"chr1", 0, 12}};
    const auto region_batch = engine.evaluate({region}, filters);
    if (!region_batch.errors.empty() || region_batch.results.size() != 1) return EXIT_FAILURE;
    const auto& region_evidence = std::get<bamseek::RegionEvidence>(region_batch.results.front());
    if (!region_evidence.candidates.empty()) {
        std::cerr << "Reference-matching test reads should not yield candidates\n";
        return EXIT_FAILURE;
    }
    bool rejected_insecure_resource = false;
    try {
        bamseek::EvidenceEngine insecure({.uri = "http://example.com/sample.bam"});
        (void)insecure;
    } catch (const std::runtime_error&) {
        rejected_insecure_resource = true;
    }
    if (!rejected_insecure_resource) {
        std::cerr << "Insecure remote resource should have been rejected before access\n";
        return EXIT_FAILURE;
    }

    bamseek::EvidenceEngine evidence_engine({.uri = BAM_SEEK_EVIDENCE_BAM, .reference_uri = BAM_SEEK_EVIDENCE_REFERENCE});
    bamseek::FilterSettings molecule_filters;
    molecule_filters.minimum_mapping_quality = 20;
    molecule_filters.minimum_base_quality = 20;
    molecule_filters.molecule_mode = bamseek::MoleculeMode::selected_tag;
    molecule_filters.molecule_tag = "MI";
    const auto snv_batch = evidence_engine.evaluate({bamseek::VariantQuery{"chr1:15 A>T", "chr1", 14, "A", "T"}}, molecule_filters);
    if (!snv_batch.errors.empty() || snv_batch.results.size() != 1) return EXIT_FAILURE;
    const auto& snv = std::get<bamseek::VariantEvidence>(snv_batch.results.front());
    if (snv.counts.reference_reads != 2 || snv.counts.alternate_reads != 3 || snv.counts.other_reads != 2
        || snv.counts.reference_forward_reads != 1 || snv.counts.reference_reverse_reads != 1
        || snv.counts.alternate_forward_reads != 2 || snv.counts.alternate_reverse_reads != 1
        || std::abs(snv.counts.allele_fraction() - 0.6) > 1e-12
        || !snv.molecule_counts_available || snv.counts.alternate_molecules != 3 || snv.counts.reference_molecules != 2
        || snv.counts.other_molecules != 2
        || std::abs(snv.counts.molecule_allele_fraction() - 0.6) > 1e-12
        || snv.reads_missing_molecule_tag != 1 || !snv.counts.strand_bias_p_value()) {
        std::cerr << "SNV, strand, or molecule evidence regression\n";
        return EXIT_FAILURE;
    }

    const auto window = evidence_engine.base_counts("chr1", 9, 40, molecule_filters);
    const auto at = [&window](const std::vector<int>& column, const std::int64_t position) {
        return column[static_cast<std::size_t>(position - window.start)];
    };
    if (window.contig != "chr1" || window.start != 9 || window.end != 40 || window.a.size() != 31
        || at(window.a, 14) != 2 || at(window.t, 14) != 3 || at(window.c, 14) != 1 || at(window.n, 14) != 1
        || at(window.g, 14) != 0 || at(window.deletions, 14) != 0
        || at(window.a, 34) != 4 || at(window.insertions, 34) != 1
        || at(window.g, 35) != 3 || at(window.deletions, 35) != 1 || at(window.insertions, 35) != 0) {
        std::cerr << "Base-count window regression\n";
        return EXIT_FAILURE;
    }
    bool rejected_wide_window = false;
    try {
        (void)evidence_engine.base_counts("chr1", 0, bamseek::maximum_base_count_window + 1, molecule_filters);
    } catch (const std::invalid_argument&) {
        rejected_wide_window = true;
    }
    if (!rejected_wide_window) {
        std::cerr << "Oversized base-count window should be rejected\n";
        return EXIT_FAILURE;
    }

    // The Visualization tab's one-pass window must agree with base_counts for
    // the filtered tallies and keep every displayed read.
    const auto view = evidence_engine.alignment_view("1", 9, 40, molecule_filters);
    if (view.contig != "chr1" || view.filtered.a != window.a || view.filtered.c != window.c
        || view.filtered.g != window.g || view.filtered.t != window.t || view.filtered.n != window.n
        || view.filtered.deletions != window.deletions || view.filtered.insertions != window.insertions
        || view.filtered.low_quality != window.low_quality || view.truncated
        || view.total_alignments != view.alignments.size() || view.alignments.empty()) {
        std::cerr << "Alignment view regression\n";
        return EXIT_FAILURE;
    }
    for (std::size_t i = 0; i < view.coverage.a.size(); ++i) {
        const auto coverage = view.coverage.a[i] + view.coverage.c[i] + view.coverage.g[i] + view.coverage.t[i] + view.coverage.n[i];
        const auto filtered = view.filtered.a[i] + view.filtered.c[i] + view.filtered.g[i] + view.filtered.t[i]
            + view.filtered.n[i] + view.filtered.low_quality[i];
        if (coverage < filtered - view.filtered.low_quality[i] || view.coverage.low_quality[i] != 0) {
            std::cerr << "Coverage tallies must include every displayed base\n";
            return EXIT_FAILURE;
        }
    }

    auto auto_filters = molecule_filters;
    auto_filters.molecule_mode = bamseek::MoleculeMode::auto_detect;
    const auto auto_batch = evidence_engine.evaluate(
        {bamseek::VariantQuery{"chr1:15 A>T", "chr1", 14, "A", "T"}}, auto_filters);
    const auto& auto_snv = std::get<bamseek::VariantEvidence>(auto_batch.results.front());
    if (!auto_snv.molecule_counts_available || auto_snv.counts.alternate_molecules != 3
        || auto_snv.molecule_tag_used != "paired fragments by read name") {
        std::cerr << "Auto grouping must fall back to read pairs/fragments\n";
        return EXIT_FAILURE;
    }

    auto paired_filters = molecule_filters;
    paired_filters.molecule_mode = bamseek::MoleculeMode::raw_reads;
    paired_filters.molecule_tag.clear();
    const auto paired_batch = evidence_engine.evaluate(
        {bamseek::VariantQuery{"chr1:75 A>T", "chr1", 74, "A", "T"}}, paired_filters);
    if (!paired_batch.errors.empty() || paired_batch.results.size() != 1) return EXIT_FAILURE;
    const auto& paired = std::get<bamseek::VariantEvidence>(paired_batch.results.front());
    if (paired.counts.reference_reads != 2 || paired.counts.alternate_reads != 3
        || paired.counts.informative_read_depth() != 5 || std::abs(paired.counts.allele_fraction() - 0.6) > 1e-12
        || paired.counts.reference_molecules != 1 || paired.counts.alternate_molecules != 2
        || paired.counts.molecule_depth() != 3
        || std::abs(paired.counts.molecule_allele_fraction() - (2.0 / 3.0)) > 1e-12
        || paired.molecule_tag_used != "paired fragments by read name") {
        std::cerr << "Read-pair molecule consensus regression\n";
        return EXIT_FAILURE;
    }

    bamseek::EvidenceCounts biallelic_denominator;
    biallelic_denominator.reference_reads = 6;
    biallelic_denominator.alternate_reads = 4;
    biallelic_denominator.other_reads = 90;
    biallelic_denominator.reference_molecules = 3;
    biallelic_denominator.alternate_molecules = 2;
    biallelic_denominator.other_molecules = 45;
    if (std::abs(biallelic_denominator.allele_fraction() - 0.4) > 1e-12
        || std::abs(biallelic_denominator.molecule_allele_fraction() - 0.4) > 1e-12) {
        std::cerr << "OTHER/N observations must be excluded from both VAF denominators\n";
        return EXIT_FAILURE;
    }

    auto raw_filters = molecule_filters;
    raw_filters.molecule_mode = bamseek::MoleculeMode::raw_reads;
    const auto insertion_batch = evidence_engine.evaluate(
        {bamseek::VariantQuery{"chr1:35 A>AT", "chr1", 34, "A", "AT"}}, raw_filters);
    const auto& insertion = std::get<bamseek::VariantEvidence>(insertion_batch.results.front());
    if (!insertion_batch.errors.empty() || insertion.counts.alternate_reads != 1 || insertion.counts.reference_reads != 1
        || insertion.counts.other_reads != 1 || insertion.counts.depth() != 3
        || insertion.overlapping_alignments != 4 || insertion.low_base_quality_alignments != 1) {
        std::cerr << "Insertion quality or adjacent deletion classification regression\n";
        return EXIT_FAILURE;
    }

    const auto deletion_batch = evidence_engine.evaluate(
        {bamseek::VariantQuery{"chr1:55 AAA>A", "chr1", 54, "AAA", "A"}}, raw_filters);
    const auto& deletion = std::get<bamseek::VariantEvidence>(deletion_batch.results.front());
    if (!deletion_batch.errors.empty() || deletion.counts.alternate_reads != 1 || deletion.counts.reference_reads != 1
        || deletion.counts.other_reads != 1) {
        std::cerr << "Exact deletion classification regression\n";
        return EXIT_FAILURE;
    }

    const auto paired_insertion_batch = evidence_engine.evaluate(
        {bamseek::VariantQuery{"chr1:85 A>AT", "chr1", 84, "A", "AT"}}, raw_filters);
    const auto& paired_insertion = std::get<bamseek::VariantEvidence>(paired_insertion_batch.results.front());
    if (!paired_insertion_batch.errors.empty() || paired_insertion.counts.alternate_reads != 2
        || paired_insertion.counts.reference_reads != 0 || paired_insertion.counts.alternate_molecules != 1
        || paired_insertion.counts.molecule_depth() != 1
        || std::abs(paired_insertion.counts.allele_fraction() - 1.0) > 1e-12
        || std::abs(paired_insertion.counts.molecule_allele_fraction() - 1.0) > 1e-12) {
        std::cerr << "Insertion read pairs must remain two reads but collapse to one molecule\n";
        return EXIT_FAILURE;
    }

    auto phase_filters = raw_filters;
    phase_filters.minimum_phasing_support = 2;
    phase_filters.maximum_phasing_conflict_fraction = 0.1;
    const auto phase_variant = [](const char* label, const std::int64_t position, const char* alternate) {
        return bamseek::VariantQuery{label, "chr1", position, "A", alternate, "PHASE1"};
    };
    const auto cis = evidence_engine.phase_pair(
        phase_variant("PHASE1 c.2A>C", 1, "C"), phase_variant("PHASE1 c.7A>G", 6, "G"), phase_filters);
    if (cis.classification != bamseek::PhaseClassification::cis || !cis.direct_phasing_possible
        || cis.genomic_distance != 5 || cis.counts.alternate_alternate != 2
        || cis.counts.reference_reference != 2 || cis.counts.informative_molecules() != 4
        || cis.discordant_molecules != 0 || bamseek::phase_name(cis.classification) != "cis") {
        std::cerr << "Paired-fragment cis phasing regression\n";
        return EXIT_FAILURE;
    }

    const auto trans = evidence_engine.phase_pair(
        phase_variant("PHASE1 c.46A>C", 45, "C"), phase_variant("PHASE1 c.51A>G", 50, "G"), phase_filters);
    if (trans.classification != bamseek::PhaseClassification::trans || !trans.direct_phasing_possible
        || trans.counts.alternate_reference != 2 || trans.counts.reference_alternate != 2
        || trans.counts.alternate_alternate != 0 || trans.counts.informative_molecules() != 4
        || trans.discordant_molecules != 0 || bamseek::phase_name(trans.classification) != "trans") {
        std::cerr << "Reciprocal trans phasing regression\n";
        return EXIT_FAILURE;
    }

    const auto underpowered = evidence_engine.phase_pair(
        phase_variant("PHASE1 c.62A>C", 61, "C"), phase_variant("PHASE1 c.67A>G", 66, "G"), phase_filters);
    if (underpowered.classification != bamseek::PhaseClassification::indeterminate
        || underpowered.counts.alternate_alternate != 1 || !underpowered.direct_phasing_possible) {
        std::cerr << "Underpowered phase evidence must remain indeterminate\n";
        return EXIT_FAILURE;
    }

    const auto unsequenced_gap = evidence_engine.phase_pair(
        phase_variant("PHASE1 c.5A>T", 4, "T"), phase_variant("PHASE1 c.7A>G", 6, "G"), phase_filters);
    if (unsequenced_gap.classification != bamseek::PhaseClassification::too_far_apart
        || unsequenced_gap.direct_phasing_possible || unsequenced_gap.counts.informative_molecules() != 0
        || bamseek::phase_name(unsequenced_gap.classification) != "too far apart to phase") {
        std::cerr << "An inferred insert gap must not be treated as observed sequence\n";
        return EXIT_FAILURE;
    }

    const auto local_phase = evidence_engine.dev_local_phase({
        phase_variant("LOCAL1 c.102A>C", 101, "C"),
        phase_variant("LOCAL1 c.126A>C", 125, "C")}, phase_filters);
    if (local_phase.size() != 1
        || local_phase.front().classification != bamseek::DevLocalPhaseClassification::cis
        || local_phase.front().discovered_snps < 2
        || local_phase.front().supporting_chains < 1
        || local_phase.front().chain_positions.size() < 2
        || bamseek::dev_local_phase_name(local_phase.front().classification) != "cis") {
        std::cerr << "Dev local phasing must recruit bridge reads through high-confidence rare markers\n";
        return EXIT_FAILURE;
    }

    auto stricter_local_filters = phase_filters;
    stricter_local_filters.minimum_phasing_support = 4;
    const auto under_supported_local_phase = evidence_engine.dev_local_phase({
        phase_variant("LOCAL1 c.102A>C", 101, "C"),
        phase_variant("LOCAL1 c.126A>C", 125, "C")}, stricter_local_filters);
    if (under_supported_local_phase.size() != 1
        || under_supported_local_phase.front().classification != bamseek::DevLocalPhaseClassification::unresolved) {
        std::cerr << "Rare marker chains below the configured high-confidence support must remain unresolved\n";
        return EXIT_FAILURE;
    }

    const auto local_opposite_alleles = evidence_engine.dev_local_phase({
        phase_variant("LOCAL3 c.142A>C", 141, "C"),
        phase_variant("LOCAL3 c.166A>C", 165, "C")}, phase_filters);
    if (local_opposite_alleles.size() != 1
        || local_opposite_alleles.front().classification != bamseek::DevLocalPhaseClassification::trans
        || local_opposite_alleles.front().common_snps < 2
        || local_opposite_alleles.front().supporting_chains < 1
        || bamseek::dev_local_phase_name(local_opposite_alleles.front().classification) != "trans") {
        std::cerr << "Dev local phasing must use specific opposite common-marker haplotypes to support trans\n";
        return EXIT_FAILURE;
    }

    const auto local_unresolved = evidence_engine.dev_local_phase({
        phase_variant("LOCAL2 c.69A>T", 68, "T"),
        phase_variant("LOCAL2 c.96A>C", 95, "C")}, phase_filters);
    if (local_unresolved.size() != 1
        || local_unresolved.front().classification != bamseek::DevLocalPhaseClassification::unresolved) {
        std::cerr << "Amplicon or coverage gaps must remain unresolved in dev local phasing\n";
        return EXIT_FAILURE;
    }

    const auto alias_cache_key = bamseek::evidence_cache_key(
        bamseek::VariantQuery{"1:85 A>AT", "1", 84, "A", "AT"}, raw_filters);
    const auto canonical_cache_key = bamseek::evidence_cache_key(
        bamseek::VariantQuery{"chr1:85 A>AT", "chr1", 84, "A", "AT"}, raw_filters);
    auto changed_filter = raw_filters;
    ++changed_filter.minimum_base_quality;
    if (alias_cache_key != canonical_cache_key
        || canonical_cache_key == bamseek::evidence_cache_key(
            bamseek::VariantQuery{"chr1:85 A>AT", "chr1", 84, "A", "AT"}, changed_filter)) {
        std::cerr << "Evidence cache keys must normalize contig aliases and include filters\n";
        return EXIT_FAILURE;
    }

    const auto mismatch = evidence_engine.evaluate(
        {bamseek::VariantQuery{"chr1:15 C>T", "chr1", 14, "C", "T"}}, raw_filters);
    if (!mismatch.results.empty() || mismatch.errors.size() != 1) {
        std::cerr << "Reference mismatch should be reported as an error\n";
        return EXIT_FAILURE;
    }
    auto invalid_filters = raw_filters;
    invalid_filters.minimum_variant_allele_fraction = 1.1;
    bool rejected_invalid_filters = false;
    try {
        (void)evidence_engine.evaluate({bamseek::VariantQuery{"chr1:15 A>T", "chr1", 14, "A", "T"}}, invalid_filters);
    } catch (const std::invalid_argument&) {
        rejected_invalid_filters = true;
    }
    if (!rejected_invalid_filters) {
        std::cerr << "Invalid filter ranges must be rejected\n";
        return EXIT_FAILURE;
    }
    auto invalid_phase_filters = raw_filters;
    invalid_phase_filters.maximum_phasing_conflict_fraction = 1.1;
    bool rejected_invalid_phase_filters = false;
    try {
        (void)evidence_engine.phase_pair(
            phase_variant("PHASE1 c.2A>C", 1, "C"), phase_variant("PHASE1 c.7A>G", 6, "G"),
            invalid_phase_filters);
    } catch (const std::invalid_argument&) {
        rejected_invalid_phase_filters = true;
    }
    if (!rejected_invalid_phase_filters) {
        std::cerr << "Invalid phasing thresholds must be rejected\n";
        return EXIT_FAILURE;
    }

    struct Jak2Fixture {
        const char* path;
        int depth;
        int alternate_reads;
        double vaf;
        const char* header_contig;
    };
    const Jak2Fixture jak2_fixtures[]{
        {BAM_SEEK_JAK2_NEGATIVE_BAM, 120, 0, 0.0, "chr9"},
        {BAM_SEEK_JAK2_25PCT_BAM, 150, 38, 38.0 / 150.0, "chr9"},
        {BAM_SEEK_JAK2_28PCT_BAM, 180, 50, 50.0 / 180.0, "9"},
    };
    bamseek::FilterSettings jak2_filters;
    jak2_filters.minimum_mapping_quality = 20;
    jak2_filters.minimum_base_quality = 20;
    jak2_filters.minimum_variant_allele_fraction = 0.05;
    jak2_filters.molecule_mode = bamseek::MoleculeMode::auto_detect;
    const bamseek::VariantQuery jak2_v617f{
        "JAK2 c.1849G>T p.V617F chr9:5073770 G>T", "chr9", 5073769, "G", "T",
        "JAK2", "NM_004972.4", "c.1849G>T", "p.V617F"};
    for (const auto& fixture : jak2_fixtures) {
        bamseek::EvidenceEngine jak2_engine({.uri = fixture.path});
        const auto result = jak2_engine.evaluate({jak2_v617f}, jak2_filters);
        if (!result.errors.empty() || result.results.size() != 1) {
            std::cerr << "JAK2 fixture could not be evaluated: " << fixture.path << '\n';
            return EXIT_FAILURE;
        }
        const auto& observed = std::get<bamseek::VariantEvidence>(result.results.front());
        if (observed.counts.depth() != fixture.depth || observed.counts.alternate_reads != fixture.alternate_reads
            || std::abs(observed.counts.allele_fraction() - fixture.vaf) > 1e-12
            || !observed.molecule_counts_available || observed.counts.alternate_molecules != fixture.alternate_reads
            || observed.passes_thresholds != (fixture.alternate_reads > 0)) {
            std::cerr << "Incorrect JAK2 evidence for " << fixture.path << ": depth=" << observed.counts.depth()
                      << " alt=" << observed.counts.alternate_reads << " VAF=" << observed.counts.allele_fraction()
                      << " alt molecules=" << observed.counts.alternate_molecules << '\n';
            return EXIT_FAILURE;
        }
        const auto jak2_pileup = jak2_engine.pileup(jak2_v617f, jak2_filters, 0);
        if (jak2_pileup.total_alignments != static_cast<std::size_t>(fixture.depth)
            || jak2_pileup.query.contig != fixture.header_contig) {
            std::cerr << "Incorrect aliased JAK2 pileup for " << fixture.path << '\n';
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}
