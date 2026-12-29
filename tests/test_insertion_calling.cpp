// Long insertions near read ends: aligners soft-clip the inserted bases rather
// than writing an I operation, so most ALT reads carry no insertion in their
// CIGAR. tests/data/insertion_clips.sam (from tests/generate_insertion_sam.py)
// holds 25% ALT reads for a 49 bp tandem duplication and a 49 bp novel
// insertion, with 1% base errors. Each read name records its true allele.

#include <bamseek/evidence.hpp>

#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
#include <variant>

namespace {

int failures = 0;

void expect(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "FAIL: " << message << '\n';
        ++failures;
    }
}

void check_insertion(bamseek::EvidenceEngine& engine, const std::string& contig, const std::string& alternate,
                     int minimum_alternate_reads) {
    const bamseek::VariantQuery query{contig + " insertion", contig, 1000, alternate.substr(0, 1), alternate};
    const auto batch = engine.evaluate({query}, bamseek::FilterSettings{});
    expect(batch.errors.empty(), contig + ": evaluation reported errors");
    if (batch.results.empty() || !std::holds_alternative<bamseek::VariantEvidence>(batch.results.front())) {
        expect(false, contig + ": no evidence returned");
        return;
    }
    const auto& evidence = std::get<bamseek::VariantEvidence>(batch.results.front());

    int alt_called_ref = 0;
    int ref_called_alt = 0;
    for (const auto& read : evidence.reads) {
        const bool truly_alt = read.read_name.find("_alt_") != std::string::npos;
        if (truly_alt && read.allele == bamseek::Allele::reference) ++alt_called_ref;
        if (!truly_alt && read.allele == bamseek::Allele::alternate) ++ref_called_alt;
    }
    const auto& counts = evidence.counts;
    const double vaf = counts.allele_fraction();
    std::cout << contig << ": ALT " << counts.alternate_reads << " REF " << counts.reference_reads << " OTHER "
              << counts.other_reads << " VAF " << 100 * vaf << "%\n";

    expect(alt_called_ref == 0, contig + ": " + std::to_string(alt_called_ref) + " ALT reads counted as REF");
    expect(ref_called_alt == 0, contig + ": " + std::to_string(ref_called_alt) + " REF reads counted as ALT");
    expect(counts.alternate_reads >= minimum_alternate_reads,
           contig + ": only " + std::to_string(counts.alternate_reads) + " ALT reads");
    expect(vaf > 0.18 && vaf < 0.35, contig + ": VAF " + std::to_string(vaf) + " is far from the true 25%");
    expect(counts.alternate_molecules > 0, contig + ": no ALT molecules");
}

// Phasing must see the same insertion reads as the VAF. The partner is a
// placeholder SNV 5 bp right of the anchor that no read carries, so every read
// that is ALT for the insertion and covers the SNV is an alternate_reference
// molecule (reads have no molecule tag, so each read is its own molecule).
void check_insertion_phasing(bamseek::EvidenceEngine& engine, const std::string& contig, const std::string& alternate,
                             const std::string& snv_reference) {
    const bamseek::VariantQuery insertion{contig + " insertion", contig, 1000, alternate.substr(0, 1), alternate};
    const bamseek::VariantQuery snv{contig + " snv", contig, 1005, snv_reference, snv_reference == "A" ? "T" : "A"};
    const auto batch = engine.evaluate({insertion, snv}, bamseek::FilterSettings{});
    if (batch.results.size() != 2 || !std::holds_alternative<bamseek::VariantEvidence>(batch.results[0])
        || !std::holds_alternative<bamseek::VariantEvidence>(batch.results[1])) {
        expect(false, contig + ": no evidence returned for phasing");
        return;
    }
    std::set<std::string> insertion_alt;
    for (const auto& read : std::get<bamseek::VariantEvidence>(batch.results[0]).reads) {
        if (read.allele == bamseek::Allele::alternate) insertion_alt.insert(read.read_name);
    }
    int expected = 0;
    for (const auto& read : std::get<bamseek::VariantEvidence>(batch.results[1]).reads) {
        if (read.allele == bamseek::Allele::reference && insertion_alt.contains(read.read_name)) ++expected;
    }
    const auto phase = engine.phase_pair(insertion, snv, bamseek::FilterSettings{});
    std::cout << contig << " phasing: insertion ALT + SNV REF molecules " << phase.counts.alternate_reference
              << " (expected " << expected << ")\n";
    expect(expected > 0, contig + ": no reads link the insertion and the SNV");
    expect(phase.counts.alternate_reference == expected,
           contig + ": phasing saw " + std::to_string(phase.counts.alternate_reference)
               + " insertion ALT molecules, VAF calling saw " + std::to_string(expected));
    expect(phase.counts.alternate_alternate == 0, contig + ": phasing called the placeholder SNV");
}

}  // namespace

int main() {
    bamseek::EvidenceEngine engine({.uri = BAM_SEEK_INSERTION_BAM});
    // dup: 28 ALT reads, of which the ones ending inside the duplicated bases
    // cannot tell ALT from REF. novel: 30 ALT reads, all informative.
    check_insertion(engine, "dup", "ATGTTGTTTTAAGTTAGAGTTGGACATCTATACGTCAGTCCTAAACATAG", 18);
    check_insertion(engine, "novel", "CATTTTAGCGAACAAACCTGACGTAAAGCTTACACTCCTTCCTACACAGC", 26);
    check_insertion_phasing(engine, "dup", "ATGTTGTTTTAAGTTAGAGTTGGACATCTATACGTCAGTCCTAAACATAG", "G");
    check_insertion_phasing(engine, "novel", "CATTTTAGCGAACAAACCTGACGTAAAGCTTACACTCCTTCCTACACAGC", "C");
    if (failures != 0) {
        std::cerr << failures << " insertion check(s) failed\n";
        return EXIT_FAILURE;
    }
    std::cout << "insertion calling tests passed\n";
    return EXIT_SUCCESS;
}
