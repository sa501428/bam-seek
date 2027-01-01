#include <bamseek/comparison.hpp>

#include <cstdlib>
#include <iostream>
#include <regex>
#include <string_view>

namespace {

bamseek::VariantQuery variant(std::string gene, std::string coding, std::string protein,
                              std::string contig, const std::int64_t position) {
    return {gene + ' ' + coding, std::move(contig), position, "A", "T", std::move(gene), {},
        std::move(coding), std::move(protein), "missense_variant"};
}

bamseek::ComparativeEvidence evidence(const bamseek::VariantQuery& query, const std::string& bam,
                                      const bool current_bam, const bamseek::VariantOrigin origin,
                                      const int alt_reads, const int ref_reads, const int alt_molecules) {
    bamseek::EvidenceCounts counts;
    counts.alternate_reads = alt_reads;
    counts.reference_reads = ref_reads;
    counts.alternate_molecules = alt_molecules;
    counts.reference_molecules = ref_reads;
    bamseek::VariantEvidence observed;
    observed.query = query;
    observed.counts = counts;
    observed.molecule_counts_available = true;
    return {bam, current_bam, origin, std::move(observed)};
}

std::size_t occurrences(const std::string& text, const std::string_view needle) {
    std::size_t count = 0;
    std::size_t offset = 0;
    while ((offset = text.find(needle, offset)) != std::string::npos) {
        ++count;
        offset += needle.size();
    }
    return count;
}

// Every evidence count gives reads; molecules appear only right after the
// reads, always when there are ALT reads, and otherwise only for a nonzero
// ALT molecule count. Returns what breaks the rule.
std::string count_rule_violation(const std::string& text) {
    static const std::regex count(R"((\d+)/(\d+) consensus reads(, (\d+|N/A) molecules?)?)");
    std::size_t molecule_counts = 0;
    for (auto match = std::sregex_iterator(text.begin(), text.end(), count); match != std::sregex_iterator(); ++match) {
        const bool alternate = std::stoi((*match)[1].str()) > 0;
        const bool molecules = (*match)[3].matched;
        if (alternate && !molecules) return "ALT reads without molecules: " + match->str();
        if (!alternate && molecules && (*match)[4].str() == "0") return "0 molecules for 0 ALT reads: " + match->str();
        molecule_counts += molecules ? 1 : 0;
    }
    if (occurrences(text, "molecule") != molecule_counts) return "a molecule count without its read count";
    return {};
}

}  // namespace

int main() {
    const auto current_a = variant("JAK2", "c.1849G>T", "p.V617F", "chr9", 5073769);
    const auto current_a_duplicate = variant("jak2", "c.1849G>T", "p.V617F", "9", 5073769);
    const auto shared_current = variant("TP53", "c.743G>A", "p.R248Q", "chr17", 7674220);
    const auto shared_historical = variant("tp53", "c.999G>A", "p.R248Q", "17", 7674220);
    const auto historical_only = variant("TET2", "c.5162T>G", "p.L1721W", "chr4", 105235420);
    const auto classified = bamseek::classify_variants(
        {current_a, current_a_duplicate, shared_current}, {shared_historical, historical_only, historical_only});
    if (classified.size() != 3 || classified[0].origin != bamseek::VariantOrigin::current
        || classified[1].origin != bamseek::VariantOrigin::both
        || classified[2].origin != bamseek::VariantOrigin::historical) {
        std::cerr << "Variant origin deduplication failed\n";
        return EXIT_FAILURE;
    }

    // Same protein label, different loci: two variants, not one.
    const bamseek::VariantQuery splice_a{"a", "chr17", 100, "A", "G", "TP53", {}, "c.375+1G>A", "p.?", {}};
    const bamseek::VariantQuery splice_b{"b", "chr17", 900, "A", "G", "TP53", {}, "c.559+1G>A", "p.?", {}};
    // Same allele, with and without annotation, padding, and a chr prefix.
    const bamseek::VariantQuery annotated{"c", "chr9", 99, "CAG", "C", "NOTCH1", {}, "c.7541_7542delCT", "p.P2514fs", {}};
    const bamseek::VariantQuery padded{"d", "9", 98, "GCAGT", "GCT", {}, {}, {}, {}, {}};
    // One deletion written at both ends of a repeat.
    const bamseek::VariantQuery right{"e", "chr9", 5070033, "AAATGAA", "A", "JAK2", {}, "c.1624_1629del", {}, {}};
    const bamseek::VariantQuery left{"f", "9", 5070032, "GAAATGA", "G", "jak2", {}, "c.1624_1629del", {}, {}};
    if (bamseek::same_annotated_variant(splice_a, splice_b) || !bamseek::same_annotated_variant(annotated, padded)
        || !bamseek::same_annotated_variant(right, left)) {
        std::cerr << "Variant identity failed\n";
        return EXIT_FAILURE;
    }
    // The middle anchor supplies the missing base, even when submitted last.
    const bamseek::VariantQuery start{"start", "chr1", 100, "A", "AA"};
    const bamseek::VariantQuery middle{"middle", "1", 101, "A", "AA", "GENE"};
    const bamseek::VariantQuery end{"end", "chr1", 102, "A", "AA"};
    // The leftmost current spelling is shown.
    for (const auto& [joined, position] : {std::pair{bamseek::classify_variants({start, end}, {middle}), 100},
                                           std::pair{bamseek::classify_variants({middle, start}, {end}), 100},
                                           std::pair{bamseek::classify_variants({end, middle}, {start}), 101}}) {
        if (joined.size() != 1 || joined.front().origin != bamseek::VariantOrigin::both
            || joined.front().query.position != position || joined.front().query.gene != "GENE") {
            std::cerr << "Repeat-shifted variants depended on input order\n";
            return EXIT_FAILURE;
        }
    }
    // Historical spellings never replace a current position or label, only fill blanks.
    const auto labelled = bamseek::classify_variants(
        {{"now", "chr1", 101, "A", "AA", "GENE", "NM_2.1", "c.30dup", {}, {}}},
        {{"then", "chr1", 100, "A", "AA", "GENE", "NM_1.1", "c.12dup", "p.Lys4fs", {}}});
    if (labelled.size() != 1 || labelled.front().origin != bamseek::VariantOrigin::both
        || labelled.front().query.position != 101 || labelled.front().query.transcript != "NM_2.1"
        || labelled.front().query.coding_change != "c.30dup" || labelled.front().query.protein_change != "p.Lys4fs") {
        std::cerr << "A historical spelling replaced the current one\n";
        return EXIT_FAILURE;
    }
    if (bamseek::classify_variants({start}, {end}).size() != 2) {
        std::cerr << "Joined shifts across an unknown base without matching annotation\n";
        return EXIT_FAILURE;
    }
    // Same notation, but the REF bases break the repeat, or the sequences differ.
    const auto deletion = [](const char* transcript, const std::int64_t position, const char* reference, const char* alternate) {
        return bamseek::VariantQuery{"x", "chr1", position, reference, alternate, "G", transcript, "c.5del", {}, {}};
    };
    const auto base = deletion("NM_1.2", 100, "TT", "T");
    if (bamseek::same_annotated_variant(base, deletion("NM_1.2", 300, "CG", "C"))
        || bamseek::same_annotated_variant(base, deletion("NM_1.2", 105, "CT", "C"))
        // The bases between are unknown: one transcript is needed to join them.
        || bamseek::same_annotated_variant(base, deletion("NM_2.1", 105, "TT", "T"))
        || bamseek::same_annotated_variant(base, deletion("", 105, "TT", "T"))
        || !bamseek::same_annotated_variant(base, deletion("NM_1.3", 105, "TT", "T"))
        // Insertions: AGC after 100 and CAG after 102 only match across a repeat.
        || !bamseek::same_annotated_variant(deletion("NM_1", 100, "T", "TCAG"), deletion("NM_1", 103, "G", "GCAG"))
        || bamseek::same_annotated_variant(deletion("NM_1", 100, "T", "TCAG"), deletion("NM_1", 102, "A", "ACAG"))) {
        std::cerr << "Variant identity failed\n";
        return EXIT_FAILURE;
    }

    const auto current_b = variant("NOTCH1", "c.7330C>T", "p.Q2444*", "chr9", 139390860);
    const std::vector<bamseek::ComparativeEvidence> results{
        evidence(current_a, "old-A.bam", false, bamseek::VariantOrigin::current, 2, 98, 1),
        evidence(current_b, "old-A.bam", false, bamseek::VariantOrigin::current, 0, 75, 0),
        evidence(shared_current, "old-A.bam", false, bamseek::VariantOrigin::both, 10, 90, 5),
        evidence(current_a, "old-B.bam", false, bamseek::VariantOrigin::current, 0, 80, 0),
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 120, 0),
    };
    const auto narrative = bamseek::comparison_narrative(results);
    if (narrative.find("Historical variants not currently called —") == std::string::npos
        || narrative.find("Current variants with prior ALT evidence —") == std::string::npos
        || narrative.find("old-A.bam: JAK2 c.1849G>T (p.V617F, 2/100 consensus reads, 1 molecule)") == std::string::npos
        || narrative.find("No prior ALT reads observed —") == std::string::npos
        || narrative.find("new mutation") != std::string::npos
        || narrative.find("was not present") != std::string::npos
        || narrative.find("NOTCH1 c.7330C>T (0 ALT reads across 1 historical sample; 75 total REF reads)") == std::string::npos
        || narrative.find("does NOT identify the previously reported TET2 c.5162T>G (p.L1721W, 0/120 consensus reads) mutation.") == std::string::npos
        || narrative.find("An automated investigation in BAM-Seek does NOT identify") == std::string::npos
        || narrative.find("molecules)") != std::string::npos
        || narrative.find("level of noise") != std::string::npos
        || occurrences(narrative, "Current variants with prior ALT evidence —") != 1
        || occurrences(narrative, "No prior ALT reads observed —") != 1
        || narrative.find("TP53") != std::string::npos) {
        std::cerr << narrative << '\n';
        return EXIT_FAILURE;
    }

    const auto historical_second = variant("ASXL1", "c.1934dupG", "p.G646Wfs*12", "chr20", 32434637);
    const auto plural_narrative = bamseek::comparison_narrative({
        evidence(current_a, "old-C.bam", false, bamseek::VariantOrigin::current, 2, 98, 1),
        evidence(current_b, "old-C.bam", false, bamseek::VariantOrigin::current, 3, 97, 2),
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 120, 0),
        evidence(historical_second, "current.bam", true, bamseek::VariantOrigin::historical, 1, 119, 1),
    });
    if (plural_narrative.find("finds prior ALT evidence for the ") == std::string::npos
        || !plural_narrative.ends_with(" variants reported in the current sample.")
        || plural_narrative.find("does NOT identify the previously reported TET2 c.5162T>G (p.L1721W, 0/120 consensus reads) mutation.") == std::string::npos
        || plural_narrative.find("The previously reported ASXL1 c.1934dupG (p.G646Wfs*12, 1/120 consensus reads, 1 molecule) mutation has ALT evidence in the current sample.") == std::string::npos) {
        std::cerr << "Plural comparison grammar failed\n" << plural_narrative << '\n';
        return EXIT_FAILURE;
    }

    // Reads that match neither allele, as on another genome build, must not pass for absence.
    for (const int other_reads : {2, 3, 129}) {
        auto wrong_build = evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 2, 0);
        wrong_build.evidence.counts.other_reads = other_reads;
        const bool warned = bamseek::comparison_narrative({wrong_build}).find("Check before use — Most reads match neither REF nor ALT for ")
            != std::string::npos;
        const bool cautioned = bamseek::evidence_caution(wrong_build.evidence.counts).find("Check the genome build") != std::string::npos;
        if (warned != (other_reads > 2) || cautioned != warned) {
            std::cerr << "A REF allele that the reads do not show was not reported\n";
            return EXIT_FAILURE;
        }
    }
    // Previous samples that were not searched are named as such.
    {
        auto skipped = evidence(historical_only, "old.bam", false, bamseek::VariantOrigin::current, 0, 0, 0);
        skipped.evaluated = false;
        skipped.skipped = true;
        const auto narrative = bamseek::comparison_narrative({skipped});
        if (narrative.find("Not looked up in previous samples —") != 0 || narrative.find("could be evaluated") != std::string::npos) {
            std::cerr << "Skipped lookups were not reported\n" << narrative << '\n';
            return EXIT_FAILURE;
        }
    }

    // ALT reads that VAF leaves out still count as seen, also when no other read is usable.
    for (const int reference_reads : {0, 50}) {
        auto outside = evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, reference_reads, 0);
        outside.evidence.counts.alternate_reads_outside_vaf = 7;
        const auto outside_narrative = bamseek::comparison_narrative({outside});
        if (outside_narrative.find("NOT identify") != std::string::npos || outside_narrative.find("could not be assessed") != std::string::npos
            || outside_narrative.find("7 ALT reads not comparable with REF) mutation has ALT evidence in the current sample.") == std::string::npos) {
            std::cerr << "ALT reads outside VAF were not reported\n" << outside_narrative << '\n';
            return EXIT_FAILURE;
        }
    }

    // ALT reads without a grouped molecule still count as seen, not absent.
    const auto detected_narrative = bamseek::comparison_narrative({
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 2, 118, 0),
        evidence(historical_second, "current.bam", true, bamseek::VariantOrigin::historical, 1, 119, 1),
    });
    if (detected_narrative.find("NOT identify") != std::string::npos
        || detected_narrative.find("On automated investigation in BAM-Seek, the previously reported TET2 c.5162T>G (p.L1721W, 2/120 consensus reads, 0 molecules) and ASXL1 c.1934dupG (p.G646Wfs*12, 1/120 consensus reads, 1 molecule) mutations have ALT evidence in the current sample.") == std::string::npos) {
        std::cerr << "Historical ALT evidence wording failed\n" << detected_narrative << '\n';
        return EXIT_FAILURE;
    }

    // Strong evidence must not be described as below a threshold or as noise.
    const auto strong_narrative = bamseek::comparison_narrative({
        evidence(current_a, "current.bam", true, bamseek::VariantOrigin::current, 4, 36, 4),
        evidence(current_a, "old-C.bam", false, bamseek::VariantOrigin::current, 15, 25, 15),
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 15, 25, 15),
    });
    if (strong_narrative != "Historical variants not currently called — On automated investigation in BAM-Seek, the previously reported TET2 c.5162T>G (p.L1721W, 15/40 consensus reads, 15 molecules) mutation has ALT evidence in the current sample.\n\n"
            "Current variants with prior ALT evidence — An automated review in BAM-Seek of sequence reads from previous samples from this patient finds prior ALT evidence for the old-C.bam: JAK2 c.1849G>T (p.V617F, 15/40 consensus reads, 15 molecules) variant reported in the current sample.") {
        std::cerr << "Strong ALT evidence wording failed\n" << strong_narrative << '\n';
        return EXIT_FAILURE;
    }

    const auto multi_sample_narrative = bamseek::comparison_narrative({
        evidence(current_a, "old-A.bam", false, bamseek::VariantOrigin::current, 2, 98, 1),
        evidence(current_a, "old-B.bam", false, bamseek::VariantOrigin::current, 1, 99, 1),
        evidence(current_b, "old-A.bam", false, bamseek::VariantOrigin::current, 0, 75, 0),
        evidence(current_b, "old-B.bam", false, bamseek::VariantOrigin::current, 0, 80, 0),
    });
    if (occurrences(multi_sample_narrative, "Current variants with prior ALT evidence —") != 1
        || occurrences(multi_sample_narrative, "No prior ALT reads observed —") != 1
        || multi_sample_narrative.find("0 ALT reads across 2 historical samples; 155 total REF reads") == std::string::npos) {
        std::cerr << "Category-level multi-sample aggregation failed\n" << multi_sample_narrative << '\n';
        return EXIT_FAILURE;
    }

    // Prior ALT reads are evidence even without a grouped ALT molecule.
    const auto reads_only_narrative = bamseek::comparison_narrative({
        evidence(current_b, "old-D.bam", false, bamseek::VariantOrigin::current, 2, 98, 0),
    });
    if (reads_only_narrative.find("No prior ALT reads observed —") != std::string::npos
        || reads_only_narrative.find("old-D.bam: NOTCH1 c.7330C>T (p.Q2444*, 2/100 consensus reads, 0 molecules) variant reported in the current sample.") == std::string::npos) {
        std::cerr << "Read-only prior evidence failed\n" << reads_only_narrative << '\n';
        return EXIT_FAILURE;
    }

    // Zero depth cannot establish REF support.
    const auto uncovered_narrative = bamseek::comparison_narrative({
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 0, 0),
        evidence(historical_second, "current.bam", true, bamseek::VariantOrigin::historical, 0, 50, 0),
        evidence(current_b, "old-E.bam", false, bamseek::VariantOrigin::current, 0, 0, 0),
        evidence(current_b, "old-F.bam", false, bamseek::VariantOrigin::current, 0, 0, 0),
    });
    if (uncovered_narrative.find("An automated investigation in BAM-Seek does NOT identify the previously reported ASXL1 c.1934dupG (p.G646Wfs*12, 0/50 consensus reads) mutation. No usable reads in the current sample cover the previously reported TET2 c.5162T>G (p.L1721W) mutation, so it could not be assessed.") == std::string::npos
        || uncovered_narrative.find("No prior ALT reads observed") != std::string::npos
        || uncovered_narrative.find("Not assessable in previous samples — No usable reads in any previous sample from this patient cover the NOTCH1 c.7330C>T (p.Q2444*) variant reported in the current sample, so whether it was present previously could not be assessed.") == std::string::npos) {
        std::cerr << "Uncovered-position wording failed\n" << uncovered_narrative << '\n';
        return EXIT_FAILURE;
    }
    const auto only_uncovered = bamseek::comparison_narrative({
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 0, 0),
    });
    if (only_uncovered.find("Historical variants not currently called — On automated investigation in BAM-Seek, no usable reads in the current sample cover the previously reported TET2 c.5162T>G (p.L1721W) mutation, so it could not be assessed.") == std::string::npos) {
        std::cerr << "Uncovered-only wording failed\n" << only_uncovered << '\n';
        return EXIT_FAILURE;
    }
    if (narrative.find("Targeted manual review") != std::string::npos
        || narrative.find("An automated review in BAM-Seek of sequence reads") == std::string::npos) {
        std::cerr << "Review wording failed\n" << narrative << '\n';
        return EXIT_FAILURE;
    }

    // An ALT molecule with no ALT read left (all its reads fell to OTHER/N)
    // still counts as seen, and its molecule count is given beside the reads.
    const auto molecule_only_evidence = bamseek::comparison_narrative({
        evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 120, 1),
    });
    if (molecule_only_evidence.find("TET2 c.5162T>G (p.L1721W, 0/120 consensus reads, 1 molecule) mutation has ALT evidence in the current sample") == std::string::npos) {
        std::cerr << "Molecule-only evidence wording failed\n" << molecule_only_evidence << '\n';
        return EXIT_FAILURE;
    }

    for (const auto* text : {&narrative, &plural_narrative, &detected_narrative, &multi_sample_narrative,
                             &reads_only_narrative, &uncovered_narrative, &only_uncovered, &molecule_only_evidence}) {
        if (const auto problem = count_rule_violation(*text); !problem.empty()) {
            std::cerr << "Read/molecule count rule failed: " << problem << '\n' << *text << '\n';
            return EXIT_FAILURE;
        }
    }

    // OTHER reads and missing lookups cannot show that a variant is absent.
    auto other_only = evidence(current_b, "old-G.bam", false, bamseek::VariantOrigin::current, 0, 0, 0);
    other_only.evidence.counts.other_reads = 20;
    auto missing = evidence(current_b, "old-H.bam", false, bamseek::VariantOrigin::current, 0, 0, 0);
    missing.evaluated = false;
    auto another_missing = missing;
    another_missing.bam_name = "old-I.bam";
    const auto unavailable = bamseek::comparison_narrative({missing, another_missing});
    if (unavailable.find("No previous sample could be evaluated for the NOTCH1 c.7330C>T (not evaluated in old-H.bam and old-I.bam)") == std::string::npos
        || unavailable.find("No read") != std::string::npos || unavailable.find("No prior ALT reads observed") != std::string::npos) {
        std::cerr << "Missing lookups were treated as read evidence\n" << unavailable << '\n';
        return EXIT_FAILURE;
    }
    auto lost_other = evidence(historical_only, "current.bam", true, bamseek::VariantOrigin::historical, 0, 0, 0);
    lost_other.evidence.counts.other_reads = 20;
    auto lost_missing = evidence(historical_second, "current.bam", true, bamseek::VariantOrigin::historical, 0, 0, 0);
    lost_missing.evaluated = false;
    const auto unsupported = bamseek::comparison_narrative({other_only, missing, lost_other, lost_missing});
    const auto partial = bamseek::comparison_narrative({
        evidence(current_b, "old-A.bam", false, bamseek::VariantOrigin::current, 0, 500, 0), other_only, missing,
        evidence(current_b, "old-I.bam", false, bamseek::VariantOrigin::current, 0, 800, 0)});
    if (unsupported != "Historical variants not currently called — On automated investigation in BAM-Seek, the reads in the current sample support neither REF nor ALT for the previously reported TET2 c.5162T>G (p.L1721W) mutation, so it could not be assessed. The previously reported ASXL1 c.1934dupG (p.G646Wfs*12) mutation could not be evaluated in the current sample.\n\n"
            "Not assessable in previous samples — No read in the evaluated previous samples supports REF or ALT for the NOTCH1 c.7330C>T (20 reads supporting neither allele; not evaluated in old-H.bam) variant reported in the current sample, so whether it was present previously could not be assessed."
        || partial.find("NOTCH1 c.7330C>T (0 ALT reads across 2 of 4 historical samples; 1300 total REF reads; not assessable in old-G.bam and old-H.bam).") == std::string::npos
        || partial.find("No prior ALT reads observed") != std::string::npos) {
        std::cerr << "Incomplete evidence wording failed\n" << unsupported << "\n\n" << partial << '\n';
        return EXIT_FAILURE;
    }

    // Two transcripts can give different variants one gene and coding change.
    const auto other_transcript = variant("NOTCH1", "c.7330C>T", "p.Q2444*", "chr9", 139390999);
    const auto shared_name = bamseek::comparison_narrative({
        evidence(current_b, "old-A.bam", false, bamseek::VariantOrigin::current, 2, 98, 1),
        evidence(other_transcript, "old-A.bam", false, bamseek::VariantOrigin::current, 0, 80, 0)});
    const auto located = [](const bamseek::VariantQuery& query) {
        return "NOTCH1 c.7330C>T at " + query.contig + ':' + std::to_string(query.position + 1) + ' '
            + query.reference + '>' + query.alternate + " (";
    };
    if (shared_name.find("old-A.bam: " + located(current_b)) == std::string::npos
        || shared_name.find("in every historical sample for " + located(other_transcript)) == std::string::npos) {
        std::cerr << "Variants that share a name were not told apart\n" << shared_name << '\n';
        return EXIT_FAILURE;
    }

    bamseek::PhaseEvidence cis_phase;
    cis_phase.first = variant("JAK2", "c.1849G>T", "p.V617F", "chr9", 5073769);
    cis_phase.second = variant("JAK2", "c.1860C>A", "p.D620E", "chr9", 5073780);
    cis_phase.gene = "JAK2";
    cis_phase.genomic_distance = 11;
    cis_phase.direct_phasing_possible = true;
    cis_phase.counts.alternate_alternate = 3;
    cis_phase.counts.reference_reference = 7;
    cis_phase.classification = bamseek::PhaseClassification::cis;
    cis_phase.reason = "ALT/ALT molecules meet the configured support and conflict thresholds.";
    auto too_far_phase = cis_phase;
    too_far_phase.first = variant("TET2", "c.100A>T", {}, "chr4", 100);
    too_far_phase.second = variant("TET2", "c.900A>T", {}, "chr4", 900);
    too_far_phase.gene = "TET2";
    too_far_phase.genomic_distance = 800;
    too_far_phase.direct_phasing_possible = false;
    too_far_phase.counts = {};
    too_far_phase.classification = bamseek::PhaseClassification::too_far_apart;
    too_far_phase.reason = "No high-quality molecule directly observed both variant positions.";
    const auto phase_text = bamseek::phasing_narrative({
        {"current.bam", true, cis_phase}, {"old-A.bam", false, too_far_phase}});
    if (phase_text.find("JAK2 c.1849G>T and c.1860C>A are in cis") == std::string::npos
        || phase_text.find("AB=3, Ab=0, aB=0, ab=7") == std::string::npos
        || phase_text.find("TET2 c.100A>T and c.900A>T are too far apart to phase") == std::string::npos) {
        std::cerr << "Phasing narrative failed\n" << phase_text << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
