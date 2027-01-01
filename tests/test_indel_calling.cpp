// Long indels near read ends: aligners soft-clip the read where it stops
// matching rather than writing an I or D operation, so most ALT reads carry no
// indel in their CIGAR. tests/data/indel_clips.sam (from
// tests/generate_indel_sam.py) holds 25% ALT reads for a 49 bp tandem
// duplication, a 49 bp novel insertion, a 49 bp deletion, and a 49 bp deletion
// of one copy of a tandem repeat, with 1% base errors. Each read name records
// its true allele. The shift_* contigs hold indels that the CIGAR places
// elsewhere in a repeat than the query does. The generator describes the rest.

#include <bamseek/evidence.hpp>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <variant>
#include <vector>

namespace {

int failures = 0;

void expect(bool condition, const std::string& message) {
    if (!condition) {
        std::cerr << "FAIL: " << message << '\n';
        ++failures;
    }
}

void check_indel(bamseek::EvidenceEngine& engine, const std::string& contig, const std::string& reference,
                 const std::string& alternate, int minimum_alternate_reads) {
    const bamseek::VariantQuery query{contig + " indel", contig, 1000, reference, alternate};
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
    // Few reads: check_mixtures tests the VAF itself.
    expect(vaf > 0.18 && vaf < 0.40, contig + ": VAF " + std::to_string(vaf) + " is far from the true 25%");
    expect(counts.alternate_molecules > 0, contig + ": no ALT molecules");
}

void check_shifted(bamseek::EvidenceEngine& engine, const std::string& contig, const std::int64_t position,
                   const std::string& reference, const std::string& alternate,
                   const int alt, const int ref, const int other) {
    const auto batch = engine.evaluate({bamseek::VariantQuery{contig, contig, position, reference, alternate}}, {});
    if (batch.results.size() != 1) {
        expect(false, contig + ": no evidence returned");
        return;
    }
    const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.front()).counts;
    expect(counts.alternate_reads == alt && counts.reference_reads == ref && counts.other_reads == other,
           contig + ": ALT " + std::to_string(counts.alternate_reads) + " REF " + std::to_string(counts.reference_reads)
               + " OTHER " + std::to_string(counts.other_reads));
}

// Each contig holds both alleles equally, with fragments that start at every
// position of either haplotype or at primers. Neither allele may be counted
// more often, whichever is longer.
void check_mixtures(bamseek::EvidenceEngine& engine) {
    const std::string calr = "GCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGG";
    struct Mixture { std::string contig, reference, alternate; int minimum_reads; };
    for (const auto& mixture : {Mixture{"mix_deletion", calr, "G", 80}, Mixture{"mix_primers", calr, "G", 16},
                                Mixture{"mix_pooled", calr, "G", 70}, Mixture{"mix_spliced", calr, "G", 80},
                                Mixture{"mix_insertion", "G", "GTTCATCAGGTACCATTGCAGAACT", 80},
                                Mixture{"mix_duplication", "G", "GGGGTTTTCCGCA", 60},
                                Mixture{"mix_shorter", "GACGTAGTACGCGGTAACATGCGCACGCAG", "TA", 80},
                                Mixture{"mix_longer", "GC", "TACCATTGCAGAACTTGGCA", 80}}) {
        for (const auto mode : {bamseek::MoleculeMode::raw_reads, bamseek::MoleculeMode::auto_detect}) {
            bamseek::FilterSettings filters;
            filters.molecule_mode = mode;
            const auto batch = engine.evaluate({bamseek::VariantQuery{mixture.contig, mixture.contig, 1000, mixture.reference, mixture.alternate}}, filters);
            const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.at(0)).counts;
            expect(counts.alternate_reads == counts.reference_reads && counts.alternate_reads >= mixture.minimum_reads
                   && counts.alternate_molecules == counts.reference_molecules && counts.alternate_molecules > 0,
                   mixture.contig + ": an equal mixture gave ALT " + std::to_string(counts.alternate_reads) + " REF "
                       + std::to_string(counts.reference_reads) + " reads, ALT " + std::to_string(counts.alternate_molecules)
                       + " REF " + std::to_string(counts.reference_molecules) + " molecules");
        }
    }
    const auto batch = engine.evaluate({bamseek::VariantQuery{"mix_too_long", "mix_too_long", 1000, "G", "GTTTCCTTAGTTCTCATCCCTACGCATTCCTAGCAATGATTGCTAGAGAGAGAGGGGTTGG"}}, {});
    const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.at(0)).counts;
    expect(counts.informative_read_depth() == 0 && counts.alternate_reads_outside_vaf > 0,
           "a duplication longer than the reads needs its ALT reads reported without a VAF");
    // The intron beside the variant must not make a REF read look like ALT.
    const auto spliced = engine.evaluate({bamseek::VariantQuery{"spliced_ref", "spliced_ref", 1000, "G", "GG"}}, {});
    const auto& spliced_counts = std::get<bamseek::VariantEvidence>(spliced.results.at(0)).counts;
    expect(spliced_counts.reference_reads > 50 && spliced_counts.alternate_reads == 0 && spliced_counts.alternate_reads_outside_vaf == 0,
           "spliced REF reads gave ALT evidence");
}

// Phasing must see every indel read of the VAF, and may use those that VAF
// leaves out because REF had no equal chance to show. The partner is a
// placeholder SNV that no read carries, so every read that is ALT for the
// indel and covers the SNV is an alternate_reference molecule (reads have no
// molecule tag, so each read is its own molecule).
void check_indel_phasing(bamseek::EvidenceEngine& engine, const std::string& contig, const std::string& reference,
                         const std::string& alternate, std::int64_t snv_position, const std::string& snv_reference) {
    const bamseek::VariantQuery insertion{contig + " indel", contig, 1000, reference, alternate};
    const bamseek::VariantQuery snv{contig + " snv", contig, snv_position, snv_reference, snv_reference == "A" ? "T" : "A"};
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
    std::cout << contig << " phasing: indel ALT + SNV REF molecules " << phase.counts.alternate_reference
              << " (expected " << expected << ")\n";
    expect(expected > 0, contig + ": no reads link the indel and the SNV");
    expect(phase.counts.alternate_reference >= expected,
           contig + ": phasing saw " + std::to_string(phase.counts.alternate_reference)
               + " indel ALT molecules, VAF calling saw " + std::to_string(expected));
    expect(phase.counts.alternate_alternate == 0, contig + ": phasing called the placeholder SNV");
}

void check_evidence_boundaries() {
    bamseek::EvidenceEngine engine({.uri = BAM_SEEK_ALLELES_BAM});
    for (const auto* contig : {"edge", "edgeN"}) {
        check_shifted(engine, contig, 99, "ACCGTGATGCA", "A", 0, 0, 0);
        check_shifted(engine, contig, 99, "ACCGTG", "A", 0, 0, 0);
    }
    check_shifted(engine, "chr9", 5070033, "AAATGAA", "A", 0, 0, 0);
    check_shifted(engine, "chr9", 5073769, "G", "T", 1, 9, 0);
    // ACCC>ATTT written as an insertion beside a deletion is neither of the two,
    // also in a read that ends after the inserted bases.
    check_shifted(engine, "replace", 99, "ACCC", "ATTT", 4, 4, 0);
    check_shifted(engine, "replace", 99, "A", "ATTT", 0, 4, 3);
    check_shifted(engine, "replace", 102, "C", "CTTT", 0, 4, 0);
    check_shifted(engine, "replace", 99, "ACCC", "A", 0, 4, 3);
    const auto bases = engine.base_counts("chr9", 5073769, 5073770, {});
    expect(bases.reference_matches[0] == 9 && bases.t[0] == 1 && bases.n[0] == 0, "SEQ = counted as N");

    // SEQ = is REF only where it is aligned. Reads whose bases around an indel stay
    // unknown must not count as REF; other reads can supply those bases.
    check_shifted(engine, "eq_hidden", 106, "G", "GCAG", 0, 0, 0);
    check_shifted(engine, "eq_hidden", 106, "G", "T", 0, 4, 0);
    check_shifted(engine, "eq_known", 106, "G", "GCAG", 2, 5, 0);
    // A mate without the tag belongs to the molecule of its tagged mate.
    for (const std::string tag : {"MI", "RX", "UB"}) {
        bamseek::FilterSettings filters;
        filters.molecule_mode = bamseek::MoleculeMode::selected_tag;
        filters.molecule_tag = tag;
        const bamseek::VariantQuery first{"first", "half_tag", 99, "A", "T"};
        const bamseek::VariantQuery second{"second", "half_tag", 109, "A", "T"};
        const auto batch = engine.evaluate({first}, filters);
        const auto& evidence = std::get<bamseek::VariantEvidence>(batch.results.at(0));
        expect(evidence.counts.alternate_reads == 2 && evidence.counts.alternate_molecules == 1
               && evidence.reads_missing_molecule_tag == 1 && evidence.molecule_tag_used == tag,
               tag + ": a pair with one untagged mate was not counted as one molecule");
        const auto phase = engine.phase_pair(first, second, filters);
        expect(phase.counts.alternate_alternate == 1 && phase.classification == bamseek::PhaseClassification::indeterminate,
               tag + ": one pair met the two-molecule cis threshold");
    }

    for (const auto* contig : {"skip", "quality"}) {
        check_shifted(engine, contig, 99, "ACCGTGATGCA", "A", 0, 1, 0);
        const auto phase = engine.phase_pair({"deletion", contig, 99, "ACCGTGATGCA", "A"},
                                             {"partner", contig, 98, "G", "T"}, {});
        expect(phase.counts.reference_reference == 1 && phase.counts.alternate_reference == 0,
               "a skip or low-quality clip supported a deletion in phasing");
    }
    bamseek::FilterSettings relaxed;
    relaxed.minimum_base_quality = 0;
    const auto clip = engine.evaluate({bamseek::VariantQuery{"clip", "quality", 99, "ACCGTGATGCA", "A"}}, relaxed);
    expect(clip.results.size() == 1 && std::get<bamseek::VariantEvidence>(clip.results[0]).counts.alternate_reads == 1,
           "the distinguishing bases should count at Q0");

    for (const auto mode : {bamseek::MoleculeMode::raw_reads, bamseek::MoleculeMode::auto_detect,
                            bamseek::MoleculeMode::selected_tag}) {
        bamseek::FilterSettings filters;
        filters.molecule_mode = mode;
        filters.molecule_tag = "MI";
        const bool raw = mode == bamseek::MoleculeMode::raw_reads;
        const auto batch = engine.evaluate({bamseek::VariantQuery{"anonymous", "blank", 99, "A", "T"}}, filters);
        const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.at(0)).counts;
        expect(counts.reference_molecules == (raw ? 4 : 1) && counts.alternate_molecules == (raw ? 2 : 1),
               "anonymous reads must remain distinct unless grouped by a real tag");
        const auto anonymous = engine.phase_pair({"first", "anonymous", 99, "A", "T"},
                                                 {"second", "anonymous", 109, "A", "T"}, filters);
        expect(anonymous.counts.alternate_alternate == 2, "identical anonymous spanning records collapsed");
        // Both targets share tags with the same rare marker, but the left
        // target is only on improper mates of the reads carrying the marker.
        const auto local = engine.dev_local_phase({{"first", "local", 99, "A", "T"},
                                                   {"second", "local", 124, "A", "T"}}, filters);
        expect(local.size() == 1 && local.front().discovered_snps == 1
               && local.front().classification == bamseek::DevLocalPhaseClassification::unresolved,
               "a shared tag linked improper mates through a rare marker");
        for (const std::string contig : {"phase", "proper", "unrelated", "spanning"}) {
            const auto phase = engine.phase_pair({"first", contig, 99, "A", "T"},
                                                 {"second", contig, contig == "spanning" ? 109 : 199, "A", "T"}, filters);
            const bool valid = contig == "proper" || contig == "spanning";
            const int expected = valid ? (raw && contig == "spanning" ? 3 : 2) : 0;
            expect(phase.counts.alternate_alternate == expected && phase.direct_phasing_possible == valid,
                   contig + ": tags changed the physical linkage requirement");
        }
        // In each "family" tag one fragment is ALT/REF and the other REF/ALT, with
        // overlapping mates at its ALT locus: no fragment supports cis.
        const auto family = engine.phase_pair({"first", "family", 99, "A", "T"}, {"second", "family", 199, "A", "T"}, filters);
        expect(family.counts.alternate_alternate == 0 && family.direct_phasing_possible
               && family.counts.alternate_reference == (raw ? 2 : 0) && family.counts.reference_alternate == (raw ? 2 : 0)
               && family.counts.noninformative_molecules == (raw ? 0 : 2)
               && family.classification == (raw ? bamseek::PhaseClassification::trans : bamseek::PhaseClassification::indeterminate),
               "fragments sharing a tag were joined into a cis molecule");
        const auto majority = engine.phase_pair({"first", "majority", 99, "A", "T"}, {"second", "majority", 199, "A", "T"}, filters);
        expect(majority.counts.alternate_alternate == (raw ? 4 : 2) && majority.counts.reference_reference == (raw ? 2 : 0),
               "most fragments of a tag must decide its phase");
        // The commonest vote of a tag does not decide it without a majority.
        const auto plurality = engine.phase_pair({"first", "plurality", 99, "A", "T"},
                                                 {"second", "plurality", 199, "A", "T"}, filters);
        expect(plurality.counts.informative_molecules() == (raw ? 16 : 0)
               && plurality.counts.noninformative_molecules == (raw ? 0 : 2)
               && plurality.classification == bamseek::PhaseClassification::indeterminate,
               "3 of 8 fragments decided the phase of a tag");
        expect((plurality.reason.find("Molecules without a majority: 2 (linked fragments: AB=6, Ab=4, aB=2, ab=4, ambiguous=0).")
                != std::string::npos) == !raw, "the split of a tag's fragments is not reported: " + plurality.reason);
        const auto half = engine.evaluate({bamseek::VariantQuery{"half", "plurality", 149, "A", "T"}}, filters);
        const auto& halves = std::get<bamseek::VariantEvidence>(half.results.at(0)).counts;
        expect(halves.alternate_molecules == (raw ? 8 : 0) && halves.reference_molecules == (raw ? 4 : 0)
               && halves.other_molecules == (raw ? 4 : 2), "half of the reads decided the allele of a tag");
        const auto marker = engine.dev_local_phase({{"first", "local_plurality", 99, "A", "T"},
                                                    {"second", "local_plurality", 124, "A", "T"}}, filters);
        expect(marker.size() == 1 && marker.front().discovered_snps == 0, "half of the reads decided a marker base of a tag");
        // Read groups and mate coordinates separate templates that share a name.
        const auto merged = engine.phase_pair({"first", "merged", 99, "A", "T"}, {"second", "merged", 199, "A", "T"}, filters);
        expect(merged.counts.informative_molecules() == 0 && !merged.direct_phasing_possible,
               "templates from two read groups were linked by their name");
        const auto shared = engine.evaluate({bamseek::VariantQuery{"shared", "shared", 99, "A", "T"}}, filters);
        const auto& lanes = std::get<bamseek::VariantEvidence>(shared.results.at(0)).counts;
        expect(lanes.reference_molecules == 2 && lanes.alternate_molecules == 2 && lanes.other_molecules == 0,
               "templates from two read groups were counted as one molecule");
        const auto alias = engine.phase_pair({"first", "alias", 99, "A", "T"}, {"second", "alias", 199, "A", "T"}, filters);
        expect(alias.counts.informative_molecules() == 0 && alias.counts.noninformative_molecules == 2
               && alias.classification == bamseek::PhaseClassification::indeterminate,
               "two fragments with one name were joined into a cis molecule");
        auto optional = filters;
        optional.include_secondary = optional.include_supplementary = true;
        const auto placement = engine.phase_pair({"first", "placement", 99, "A", "T"},
                                                 {"second", "placement", 199, "A", "T"}, optional);
        expect(placement.counts.informative_molecules() == 0 && placement.reason.find("mate coordinates") != std::string::npos,
               "alternate placements of one pair were linked");
        const auto split = engine.phase_pair({"first", "split", 99, "A", "T"}, {"second", "split", 199, "A", "T"}, optional);
        expect(split.counts.alternate_alternate == 2, "a supplementary alignment was not linked to its mate");
        const auto local_merged = engine.dev_local_phase({{"first", "local_merged", 99, "A", "T"},
                                                          {"second", "local_merged", 124, "A", "T"}}, filters);
        expect(local_merged.size() == 1 && local_merged.front().discovered_snps == 1
               && local_merged.front().classification == bamseek::DevLocalPhaseClassification::unresolved,
               "reads that are not each other's mates were linked through a rare marker");
        // Each contig holds one molecule: fragments of one cell's transcript, a pair
        // with an outdated mate position, or both strands of a duplex molecule.
        for (const std::string contig : {"umi_cell", "umi_stale", "umi_duplex"}) {
            for (const std::string tag : {"MI", "RX", "UB"}) {
                auto by_tag = filters;
                by_tag.molecule_tag = tag;
                if (mode == bamseek::MoleculeMode::selected_tag
                    && (contig == "umi_cell" ? tag != "UB" : contig == "umi_stale" ? tag != "RX" : tag == "UB")) continue;
                const auto molecule = engine.evaluate({bamseek::VariantQuery{contig, contig, 99, "A", "T"}}, by_tag);
                const auto linked = engine.phase_pair({"first", contig, 99, "A", "T"}, {"second", contig, 109, "A", "T"}, by_tag);
                const int expected = raw && contig == "umi_cell" ? 3 : raw && contig == "umi_duplex" ? 2 : 1;
                expect(std::get<bamseek::VariantEvidence>(molecule.results.at(0)).counts.alternate_molecules == expected
                       && linked.counts.alternate_alternate == expected
                       && (linked.classification == bamseek::PhaseClassification::cis) == (expected > 1),
                       contig + ": one molecule was counted more than once by " + (raw ? "read name" : tag));
            }
        }
    }

    // One wrong low-quality base inside a long allele must not remove the read,
    // for either allele; a low-quality base at the junction must.
    const std::vector<bamseek::VariantQuery> balanced{
        {"deletion", "quality_del", 99, "GGTAAACCAGGTCTCTCCGCC", "G"},
        {"insertion", "quality_ins", 99, "G", "GGATTACAGGCATCCGTAACT"},
        {"delins", "quality_delins", 99, "GGTAAACCAGGTCTCT", "TG"}};
    for (const auto& query : balanced) {
        const auto batch = engine.evaluate({query}, {});
        const auto& found = std::get<bamseek::VariantEvidence>(batch.results.at(0));
        expect(found.counts.reference_reads == 2 && found.counts.alternate_reads == 2 && found.counts.other_reads == 0
               && found.low_base_quality_alignments == 2, query.contig + ": base quality favored one allele");
    }

    // Reads of a similar allele are not ALT where a low-quality base hides the difference.
    for (const auto& query : {bamseek::VariantQuery{"insertion", "relative_ins", 99, "G", "GGATTACAGGCATCCGTAACT"},
                              bamseek::VariantQuery{"delins", "relative_delins", 99, "GG", "TGATTACAGGCATCCGTAACT"}}) {
        const auto batch = engine.evaluate({query}, {});
        const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.at(0)).counts;
        expect(counts.reference_reads == 2 && counts.alternate_reads == 0 && counts.other_reads == 3,
               query.contig + ": reads of a similar allele were counted as ALT");
    }

    // Reads that are low-quality at the only base where alleles differ fit all four,
    // but only T is in the sample, also where every read is low-quality or clipped.
    struct Absent { std::string contig, reference, before, after; int alternate_reads; };
    for (const auto& allele : {Absent{"absent_ins", "G", "GGATTACAGGCA", "CCGTAACT", 7}, Absent{"absent_low", "G", "GGATTACAGGCA", "CCGTAACT", 7},
                               Absent{"absent_clip", "G", "GGATTACAGGCA", "CCGTAACT", 7}, Absent{"absent_ins2", "G", "GC", "", 7},
                               Absent{"absent_delins", "GG", "TGATTACAGGCA", "CCGTAACT", 7}, Absent{"absent_repeat", "G", "GCA", "T", 7}}) {
        for (const std::string base : {"A", "C", "G", "T"}) {
            const auto batch = engine.evaluate({bamseek::VariantQuery{base, allele.contig, 99, allele.reference, allele.before + base + allele.after}}, {});
            const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.at(0)).counts;
            expect(counts.reference_reads == 2 && counts.alternate_reads == (base == "T" ? allele.alternate_reads : 0),
                   allele.contig + " " + base + ": " + std::to_string(counts.alternate_reads) + " ALT and "
                   + std::to_string(counts.reference_reads) + " REF reads");
        }
    }
    // Mates that disagree on their tag are still one molecule.
    for (const std::string tag : {"MI", "RX", "auto", "read name"}) {
        bamseek::FilterSettings filters;
        filters.molecule_mode = tag == "auto" ? bamseek::MoleculeMode::auto_detect
            : tag == "read name" ? bamseek::MoleculeMode::raw_reads : bamseek::MoleculeMode::selected_tag;
        filters.molecule_tag = tag;
        const auto batch = engine.evaluate({bamseek::VariantQuery{"clash", "umi_clash", 99, "A", "T"}}, filters);
        const auto& counts = std::get<bamseek::VariantEvidence>(batch.results.at(0)).counts;
        const auto phase = engine.phase_pair({"first", "umi_clash", 99, "A", "T"}, {"second", "umi_clash", 109, "A", "T"}, filters);
        expect(counts.alternate_molecules == 1 && counts.reference_molecules == 4 && phase.counts.alternate_alternate == 1
               && phase.counts.reference_reference == 4 && phase.classification == bamseek::PhaseClassification::indeterminate,
               tag + ": mates that disagree on their tag were counted as two molecules");
    }

    const auto same_base = engine.phase_pair({"first", "same_base", 99, "A", "C"}, {"second", "same_base", 99, "A", "T"}, {});
    expect(same_base.classification == bamseek::PhaseClassification::indeterminate
           && same_base.reason.find("The variants overlap.") == 0, "two alleles of one base: " + same_base.reason);
    const bamseek::VariantQuery left{"first", "marker_trans", 99, "A", "T"};
    const bamseek::VariantQuery right{"second", "marker_trans", 119, "A", "T"};
    const auto contradicted = engine.dev_local_phase({left, right}, {});
    expect(engine.phase_pair(left, right, {}).classification == bamseek::PhaseClassification::trans && contradicted.size() == 1
           && contradicted.front().discovered_snps == 1
           && contradicted.front().classification == bamseek::DevLocalPhaseClassification::unresolved,
           "a rare marker outranked molecules that show trans");
    // Five of the seven molecules with the rarer variant also carry the commoner one,
    // whose many other molecules (60) must not make the pair trans.
    const bamseek::VariantQuery rarer{"rarer", "rare_cis", 99, "A", "T"};
    const bamseek::VariantQuery commoner{"commoner", "rare_cis", 119, "A", "T"};
    for (const auto& [first, second] : {std::pair{rarer, commoner}, std::pair{commoner, rarer}}) {
        const auto phase = engine.phase_pair(first, second, {});
        expect(phase.counts.alternate_alternate == 5 && phase.counts.trans_supporting_molecules() == 62
               && phase.classification == bamseek::PhaseClassification::indeterminate,
               "a rare variant on the same copy as a common one was called " + bamseek::phase_name(phase.classification));
    }
    bamseek::FilterSettings lenient;
    lenient.maximum_phasing_conflict_fraction = 0.75;
    expect(engine.phase_pair(rarer, commoner, lenient).classification == bamseek::PhaseClassification::trans,
           "the conflict limit was not applied to the molecules with the rarer variant");
    const auto markers = engine.dev_local_phase({rarer, commoner}, {});
    expect(markers.size() == 1 && markers.front().classification == bamseek::DevLocalPhaseClassification::unresolved
           && markers.front().reason.find("The markers suggest trans") == 0,
           "markers outranked molecules that carry both variants: " + markers.front().reason);
}

// Simulated samples of a known VAF in which a neighboring indel, the spelling of a
// duplication, a similar allele, low-quality bases, adapter or the edge of an exon
// or read once gave a wrong result. The stand-alone scripts are tested on the same calls.
void check_neighbors() {
    bamseek::EvidenceEngine engine({.uri = BAM_SEEK_NEIGHBOR_BAM});
    std::ifstream calls(BAM_SEEK_NEIGHBOR_CALLS);
    std::string line;
    std::getline(calls, line);
    int checked = 0;
    while (std::getline(calls, line)) {
        std::istringstream fields(line);
        std::string contig, reference, alternate;
        std::int64_t position{};
        double truth{};
        int alt{}, ref{}, other{};
        fields >> contig >> position >> reference >> alternate >> truth >> alt >> ref >> other;
        check_shifted(engine, contig, position - 1, reference, alternate, alt, ref, other);
        const double vaf = static_cast<double>(alt) / (alt + ref);
        expect(truth == 0 ? alt == 0 : std::abs(vaf - truth) < 0.06, contig + ": the expected calls are far from the true VAF");
        ++checked;
    }
    expect(checked == 24, "neighbor_indels.tsv was not read");
}

}  // namespace

int main() {
    check_evidence_boundaries();
    check_neighbors();
    bamseek::EvidenceEngine engine({.uri = BAM_SEEK_INDEL_BAM});
    const std::string dup = "ATGTTGTTTTAAGTTAGAGTTGGACATCTATACGTCAGTCCTAAACATAG";
    const std::string novel = "CATTTTAGCGAACAAACCTGACGTAAAGCTTACACTCCTTCCTACACAGC";
    const std::string deleted = "ATATTGAACGTAGGAGCCTCCCCGTCGGTAGAGACGCAAGCAAGAACCAT";
    const std::string repeat = "GAGCGCTCTCCATGGTGAGACAGTGAAGCACGGATTTGGTGGTCTGCTAA";
    // ALT reads that end inside duplicated or repeated bases cannot tell ALT
    // from REF, so those contigs expect fewer ALT calls.
    check_indel(engine, "dup", dup.substr(0, 1), dup, 16);        // 28 ALT reads
    check_indel(engine, "novel", novel.substr(0, 1), novel, 21);  // 30 ALT reads
    check_indel(engine, "del", deleted, deleted.substr(0, 1), 26);    // 30 ALT reads
    check_indel(engine, "delrep", repeat, repeat.substr(0, 1), 24);   // 39 ALT reads
    check_indel_phasing(engine, "dup", dup.substr(0, 1), dup, 1005, "G");
    check_indel_phasing(engine, "novel", novel.substr(0, 1), novel, 1005, "C");
    // Just past the deleted bases, where left-clipped deletion reads begin.
    check_indel_phasing(engine, "del", deleted, deleted.substr(0, 1), 1052, "A");
    check_indel_phasing(engine, "delrep", repeat, repeat.substr(0, 1), 1052, "C");
    check_mixtures(engine);
    check_shifted(engine, "shift_del", 1002, "AAATGAA", "A", 20, 20, 0);
    check_shifted(engine, "shift_del", 1001, "GAAATGA", "G", 20, 20, 0);  // As the CIGAR has it.
    check_shifted(engine, "shift_ins", 1006, "G", "GCAG", 20, 20, 0);
    check_shifted(engine, "shift_hom", 1005, "TT", "T", 20, 0, 0);
    check_shifted(engine, "shift_nomd", 1005, "TT", "T", 0, 0, 20);  // Unknown deleted base: not REF.
    check_shifted(engine, "not_shift", 1002, "TCATGAA", "T", 0, 20, 0);   // A different deletion; its anchor base is gone.
    // The bases around the site decide these; see context_reads in the generator.
    check_shifted(engine, "delins", 1000, "TTAAGAGAAG", "C", 20, 20, 0);
    check_shifted(engine, "long_dup", 1035, "T", "TGTTGTCTATGCCAGGGCGACGACATTGCGGGTAGTT", 20, 20, 0);
    check_shifted(engine, "long_repeat", 999, "TCAG", "T", 20, 20, 0);
    check_shifted(engine, "neighbor", 1002, "C", "CAGCGTGGAC", 20, 20, 0);
    check_shifted(engine, "neighbor", 1008, "G", "GGCCAGCGTG", 0, 20, 20);  // Another duplication of the same size.
    check_shifted(engine, "other_gap", 999, "G", "GATA", 0, 40, 0);
    check_shifted(engine, "hom_repeat", 1041, "GCAG", "G", 20, 0, 0);
    // The alignment does not spell these out, or not in every read; see aligned_reads.
    check_shifted(engine, "block_sub", 1000, "AGAGTT", "TAGTAA", 20, 20, 0);
    check_shifted(engine, "block_sub", 1000, "AGAGTT", "TACTAA", 0, 20, 20);  // One base from the sample's variant.
    check_shifted(engine, "block_sub_snp", 1000, "AAGGTCCG", "CTTCATAC", 20, 20, 0);
    check_shifted(engine, "dup_error", 1000, "G", "GAGACAATGTAGATTCAAGGAACTCCCCAAACGTTC", 19, 20, 1);
    check_shifted(engine, "delins_nearby", 99, "A", "CC", 1, 1, 1);
    check_shifted(engine, "delins_shifted_nearby", 99, "A", "CC", 1, 1, 0);
    check_shifted(engine, "long_ref_only", 99, "A" + std::string(100, 'C'), "A", 0, 0, 0);  // Nothing known beside it.
    const bamseek::VariantQuery insertion{"boundary", "chr9", 99, "A", "AT"};
    const bamseek::VariantQuery notch{"shifted panel deletion", "chr9", 139390647, "CAG", "C"};
    const auto boundary = engine.evaluate({insertion, notch}, {});
    expect(boundary.results.size() == 2, "missing insertion or filtered deletion evidence");
    if (boundary.results.size() == 2) {
        const auto& ins = std::get<bamseek::VariantEvidence>(boundary.results[0]);
        expect(ins.counts.reference_reads == 1 && ins.counts.alternate_reads == 1
               && ins.uncallable_alignments == 2 && ins.low_base_quality_alignments == 1,
               "insertion REF support requires a high-quality aligned right flank");
        const auto& del = std::get<bamseek::VariantEvidence>(boundary.results[1]);
        expect(del.counts.alternate_reads == 1 && del.counts.reference_reads == 0
               && del.overlapping_alignments == 6 && del.filtered_alignments == 4,
               "excluded reads or low-quality bases changed the shifted deletion call");
    }
    const auto filtered_phase = engine.phase_pair(notch, {"partner", "chr9", 139390652, "T", "A"}, {});
    expect(filtered_phase.counts.alternate_reference == 1, "excluded reads changed the shifted deletion phase");
    // Padding a variant with a shared base must not change which reads count:
    // reads start at 953 and have no base at 952.
    const auto depth = [&engine](const std::int64_t position, const std::string& reference, const std::string& alternate) {
        const auto batch = engine.evaluate({bamseek::VariantQuery{"padding", "shift_del", position, reference, alternate}}, {});
        return batch.results.empty() ? -1 : std::get<bamseek::VariantEvidence>(batch.results.front()).counts.depth();
    };
    expect(depth(952, "C", "T") == 40 && depth(951, "AC", "AT") == 40, "a padded allele changed the depth");
    const auto local = engine.dev_local_phase({
        {"padded", "shift_del", 951, "AC", "AT"},
        {"same target", "shift_del", 952, "C", "T"},
        {"second target", "shift_del", 975, "A", "T"}}, {});
    expect(local.size() == 1 && local.front().genomic_distance == 23,
           "local phasing did not deduplicate and measure trimmed targets");
    expect(!local.empty() && local.front().first.position == 951 && local.front().first.reference == "AC",
           "local phasing lost the submitted spelling");
    if (failures != 0) {
        std::cerr << failures << " indel check(s) failed\n";
        return EXIT_FAILURE;
    }
    std::cout << "indel calling tests passed\n";
    return EXIT_SUCCESS;
}
