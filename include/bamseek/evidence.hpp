#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <bamseek/query.hpp>
#include <igv/readers.hpp>
#include <igv/resource.hpp>

namespace bamseek {

// Thrown by a long calculation when the caller asks it to stop.
class CalculationCancelled : public std::runtime_error {
public:
    CalculationCancelled() : std::runtime_error("Calculation stopped") {}
};

// raw_reads groups alignments into paired fragments by read name; it does not use a UMI.
enum class MoleculeMode { raw_reads, auto_detect, selected_tag };
enum class Allele { reference, alternate, other, no_call };
enum class PhaseClassification { cis, trans, indeterminate, too_far_apart };
enum class DevLocalPhaseClassification { cis, trans, unresolved };

struct FilterSettings {
    int minimum_mapping_quality = 20;
    int minimum_base_quality = 20;
    bool include_duplicates = false;
    bool include_secondary = false;
    bool include_supplementary = false;
    double minimum_variant_allele_fraction = 0.0;
    int minimum_alternate_reads = 1;
    int minimum_alternate_molecules = 1;
    int minimum_phasing_support = 2;
    double maximum_phasing_conflict_fraction = 0.1;
    MoleculeMode molecule_mode = MoleculeMode::raw_reads;
    std::string molecule_tag;

    bool operator==(const FilterSettings&) const = default;
};

[[nodiscard]] std::string evidence_cache_key(const VariantQuery& query, const FilterSettings& filters);

struct ReadEvidence {
    std::string read_name;
    Allele allele = Allele::no_call;
    bool reverse_strand = false;
    int mapping_quality{};
    int minimum_base_quality{};
    std::string molecule_id;
    std::string summary;
};

struct EvidenceCounts {
    int reference_reads{};
    int alternate_reads{};
    int other_reads{};
    int reference_forward_reads{};
    int reference_reverse_reads{};
    int alternate_forward_reads{};
    int alternate_reverse_reads{};
    int reference_molecules{};
    int alternate_molecules{};
    int other_molecules{};
    // Reads that show ALT where a read of the other allele could not be told
    // apart, which would bias VAF. They are not in the counts above.
    int alternate_reads_outside_vaf{};

    [[nodiscard]] int depth() const noexcept { return reference_reads + alternate_reads + other_reads; }
    [[nodiscard]] int informative_read_depth() const noexcept { return reference_reads + alternate_reads; }
    [[nodiscard]] int molecule_depth() const noexcept { return reference_molecules + alternate_molecules; }
    [[nodiscard]] int total_molecule_depth() const noexcept {
        return reference_molecules + alternate_molecules + other_molecules;
    }
    // Whether more reads show neither allele than show REF or ALT: a sign that the
    // variant was written for another genome build, or with a wrong position or REF.
    [[nodiscard]] bool mostly_neither_allele() const noexcept {
        return other_reads >= 3 && other_reads > informative_read_depth();
    }
    [[nodiscard]] double allele_fraction() const noexcept;
    [[nodiscard]] double molecule_allele_fraction() const noexcept;
    [[nodiscard]] std::optional<double> strand_bias_p_value() const noexcept;
};

struct VariantEvidence {
    VariantQuery query;
    EvidenceCounts counts;
    int overlapping_alignments{};
    int filtered_alignments{};
    int uncallable_alignments{};
    int low_base_quality_alignments{};
    int minimum_base_quality{};  // The cutoff that this evidence was counted with.
    std::string molecule_tag_used;
    bool molecule_counts_available = false;
    int reads_missing_molecule_tag{};
    bool passes_thresholds = false;
    std::vector<ReadEvidence> reads;
};

// What a reader of the VAF must know to not misread it, or nothing: that most
// reads match neither allele, that many are left out for showing another one, or
// that the only ALT reads are not comparable with REF.
[[nodiscard]] std::string evidence_caution(const EvidenceCounts& counts);

struct RegionEvidence {
    RegionQuery query;
    std::string note;
    std::vector<VariantEvidence> candidates;
};

struct PhaseCounts {
    int alternate_alternate{};  // AB
    int alternate_reference{};  // Ab
    int reference_alternate{};  // aB
    int reference_reference{};  // ab
    int noninformative_molecules{};

    [[nodiscard]] int informative_molecules() const noexcept {
        return alternate_alternate + alternate_reference + reference_alternate + reference_reference;
    }
    [[nodiscard]] int cis_supporting_molecules() const noexcept { return alternate_alternate; }
    [[nodiscard]] int trans_supporting_molecules() const noexcept {
        return alternate_reference + reference_alternate;
    }
    // The share of the molecules with the rarer ALT that carry the other ALT too. The
    // many molecules of a commoner variant say nothing about where a rarer one is.
    [[nodiscard]] double trans_conflict_fraction() const noexcept {
        const int rarer = alternate_alternate + std::min(alternate_reference, reference_alternate);
        return rarer == 0 ? 0.0 : static_cast<double>(alternate_alternate) / rarer;
    }
};

struct PhaseEvidence {
    VariantQuery first;
    VariantQuery second;
    std::string gene;
    std::int64_t genomic_distance = -1;
    bool direct_phasing_possible = false;
    PhaseCounts counts;
    PhaseClassification classification = PhaseClassification::indeterminate;
    int discordant_molecules{};
    double discordant_fraction{};
    std::string molecule_tag_used;
    int reads_missing_molecule_tag{};
    std::string reason;
};

struct DevLocalPhaseEvidence {
    VariantQuery first;
    VariantQuery second;
    std::string gene;
    std::int64_t genomic_distance = -1;
    DevLocalPhaseClassification classification = DevLocalPhaseClassification::unresolved;
    int discovered_snps{};
    int common_snps{};
    int supporting_chains{};
    std::vector<std::int64_t> chain_positions;
    std::string chain_description;
    std::string molecule_tag_used;
    int reads_missing_molecule_tag{};
    std::string reason;
};

using QueryEvidence = std::variant<VariantEvidence, RegionEvidence>;

struct BatchEvidence {
    std::vector<QueryEvidence> results;
    std::vector<std::string> errors;
};

struct PileupData {
    VariantQuery query;
    igv::GenomicInterval interval;
    std::string reference_bases;
    bool has_reference = false;
    int minimum_base_quality{};
    std::vector<igv::Alignment> alignments;
    std::size_t total_alignments{};
    bool truncated = false;
};

// Per-position allele tallies for the visualization histogram. Every vector
// holds one entry per base in [start, end). Alignments pass the same flag and
// mapQ filters as VAF calculation; bases below the baseQ threshold are tallied
// only in low_quality. A deletion counts at every deleted reference base, and
// an insertion counts at the reference base it follows.
struct BaseCountWindow {
    std::string contig;
    std::int64_t start{};  // Zero-based, inclusive.
    std::int64_t end{};    // Zero-based, exclusive.
    std::vector<int> a;
    std::vector<int> c;
    std::vector<int> g;
    std::vector<int> t;
    std::vector<int> n;
    std::vector<int> reference_matches;  // SAM SEQ =, resolved when the viewer has a reference.
    std::vector<int> deletions;
    std::vector<int> insertions;
    std::vector<int> low_quality;
};

inline constexpr std::int64_t maximum_base_count_window = 500;

// One window of the Visualization tab, read in a single pass. alignments are
// the reads drawn in the pileup: unmapped and QC-fail reads are never shown,
// duplicates only when Settings includes them, and nothing is downsampled up
// to maximum_view_alignments. coverage tallies every drawn read at every base
// quality (the IGV-style coverage track); filtered applies BAM Seek's mapQ,
// baseQ, and flag filters exactly as VAF calculation does.
struct AlignmentView {
    std::string contig;
    std::int64_t start{};  // Zero-based, inclusive.
    std::int64_t end{};    // Zero-based, exclusive.
    std::vector<igv::Alignment> alignments;
    std::size_t total_alignments{};
    bool truncated = false;
    BaseCountWindow coverage;
    BaseCountWindow filtered;
};

inline constexpr std::int64_t maximum_alignment_view_window = 120000;
inline constexpr std::size_t maximum_view_alignments = 400000;

// Matches contig aliases such as 9, chr9, and CHR9; returns nothing when the
// name is absent or ambiguous.
[[nodiscard]] std::optional<std::string> resolve_contig_name(
    const std::vector<igv::SequenceInfo>& sequences, const std::string& requested);

class EvidenceEngine {
public:
    explicit EvidenceEngine(igv::Resource resource);
    [[nodiscard]] bool indexed() const noexcept;
    [[nodiscard]] BatchEvidence evaluate(const std::vector<Query>& queries, const FilterSettings& filters) const;
    [[nodiscard]] PhaseEvidence phase_pair(
        const VariantQuery& first, const VariantQuery& second, const FilterSettings& filters) const;
    // Throws CalculationCancelled soon after *cancel becomes true.
    [[nodiscard]] std::vector<DevLocalPhaseEvidence> dev_local_phase(
        const std::vector<VariantQuery>& variants, const FilterSettings& filters,
        const std::atomic<bool>* cancel = nullptr) const;
    [[nodiscard]] PileupData pileup(const VariantQuery& query, const FilterSettings& filters, std::int64_t padding = 80) const;
    [[nodiscard]] BaseCountWindow base_counts(
        const std::string& contig, std::int64_t start, std::int64_t end, const FilterSettings& filters) const;
    [[nodiscard]] AlignmentView alignment_view(
        const std::string& contig, std::int64_t start, std::int64_t end, const FilterSettings& filters) const;
    [[nodiscard]] const std::vector<igv::SequenceInfo>& sequences() const noexcept;

private:
    std::unique_ptr<igv::AlignmentReader> reader_;
    std::unique_ptr<igv::ReferenceReader> reference_;
};

[[nodiscard]] std::string allele_name(Allele allele);
[[nodiscard]] std::string phase_name(PhaseClassification classification);
[[nodiscard]] std::string dev_local_phase_name(DevLocalPhaseClassification classification);

}  // namespace bamseek
