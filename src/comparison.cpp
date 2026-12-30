#include <bamseek/comparison.hpp>

#include <algorithm>
#include <cctype>
#include <sstream>
#include <tuple>

namespace bamseek {
namespace {

std::string uppercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](const unsigned char character) {
        return static_cast<char>(std::toupper(character));
    });
    return value;
}

bool same_nonempty(const std::string& left, const std::string& right) {
    return !left.empty() && !right.empty() && uppercase(left) == uppercase(right);
}

std::string contig_key(const std::string& contig) {
    auto key = uppercase(contig);
    if (key.starts_with("CHR")) key.erase(0, 3);
    return key == "M" ? "MT" : key;
}

// Removes the bases REF and ALT share at the end, then at the start, keeping
// one base of each, so CAGT>CT and CAG>C compare equal.
VariantQuery trimmed(const VariantQuery& query) {
    VariantQuery result;
    result.contig = contig_key(query.contig);
    result.position = query.position;
    result.reference = uppercase(query.reference);
    result.alternate = uppercase(query.alternate);
    auto& reference = result.reference;
    auto& alternate = result.alternate;
    while (reference.size() > 1 && alternate.size() > 1 && reference.back() == alternate.back()) {
        reference.pop_back();
        alternate.pop_back();
    }
    std::size_t shared = 0;
    while (shared + 1 < std::min(reference.size(), alternate.size()) && reference[shared] == alternate[shared]) ++shared;
    reference.erase(0, shared);
    alternate.erase(0, shared);
    result.position += static_cast<std::int64_t>(shared);
    return result;
}

void merge_metadata(VariantQuery& target, const VariantQuery& source) {
    if (target.gene.empty()) target.gene = source.gene;
    if (target.transcript.empty()) target.transcript = source.transcript;
    if (target.coding_change.empty()) target.coding_change = source.coding_change;
    if (target.protein_change.empty()) target.protein_change = source.protein_change;
    if (target.variant_type.empty()) target.variant_type = source.variant_type;
}

void add_classified(std::vector<ClassifiedVariant>& classified, const VariantQuery& query, const VariantOrigin origin) {
    const auto existing = std::find_if(classified.begin(), classified.end(), [&](const auto& candidate) {
        return same_annotated_variant(candidate.query, query);
    });
    if (existing == classified.end()) {
        classified.push_back({query, origin});
        return;
    }
    merge_metadata(existing->query, query);
    if (existing->origin != origin) existing->origin = VariantOrigin::both;
}

std::string natural_list(const std::vector<std::string>& values) {
    if (values.empty()) return {};
    if (values.size() == 1) return values.front();
    if (values.size() == 2) return values[0] + " and " + values[1];
    std::string joined;
    for (std::size_t index = 0; index < values.size(); ++index) {
        if (index > 0) joined += index + 1 == values.size() ? ", and " : ", ";
        joined += values[index];
    }
    return joined;
}

std::string annotated_name(const VariantQuery& query) {
    std::string label = query.gene;
    if (!query.coding_change.empty()) {
        if (!label.empty()) label += ' ';
        label += query.coding_change;
    } else if (!query.protein_change.empty()) {
        if (!label.empty()) label += ' ';
        label += query.protein_change;
    }
    if (!label.empty()) return label;
    return query.contig + ':' + std::to_string(query.position + 1) + ' '
        + query.reference + '>' + query.alternate;
}

std::string phase_variant_name(const VariantQuery& query) {
    if (!query.coding_change.empty()) return query.coding_change;
    if (!query.protein_change.empty()) return query.protein_change;
    return query.contig + ':' + std::to_string(query.position + 1) + ' '
        + query.reference + '>' + query.alternate;
}

std::string variant_label(const VariantQuery& query) {
    auto label = annotated_name(query);
    if (!query.coding_change.empty() && !query.protein_change.empty()) label += " (" + query.protein_change + ')';
    return label;
}

std::string evidence_item(const VariantEvidence& evidence, const bool force_zero_reads, const bool include_molecules) {
    const auto& counts = evidence.counts;
    std::string label = annotated_name(evidence.query);
    std::vector<std::string> details;
    if (!evidence.query.coding_change.empty() && !evidence.query.protein_change.empty()) {
        details.push_back(evidence.query.protein_change);
    }
    details.push_back(std::to_string(force_zero_reads ? 0 : counts.alternate_reads) + '/'
        + std::to_string(counts.alternate_reads + counts.reference_reads) + " consensus reads");
    // Molecules are always given beside the reads, never alone, and only when
    // there is ALT evidence: with no ALT reads or molecules the count adds nothing.
    const bool alternate_evidence = counts.alternate_reads > 0
        || (evidence.molecule_counts_available && counts.alternate_molecules > 0);
    if (include_molecules && alternate_evidence) {
        const auto molecules = evidence.molecule_counts_available
            ? std::to_string(counts.alternate_molecules) : std::string("N/A");
        details.push_back(molecules + (molecules == "1" ? " molecule" : " molecules"));
    }
    std::string detail_text;
    for (const auto& detail : details) {
        if (!detail_text.empty()) detail_text += ", ";
        detail_text += detail;
    }
    return label + " (" + detail_text + ')';
}

bool alternate_seen(const VariantEvidence& evidence) {
    // A variant is "not seen" only with truly zero ALT reads; any ALT read (or
    // grouped ALT molecule) counts as low-level evidence.
    return evidence.counts.alternate_reads > 0
        || (evidence.molecule_counts_available && evidence.counts.alternate_molecules > 0);
}

struct RetrospectiveVariant {
    VariantQuery query;
    std::vector<const ComparativeEvidence*> observations;
};

RetrospectiveVariant& retrospective_group(
    std::vector<RetrospectiveVariant>& groups, const ComparativeEvidence& observation) {
    const auto found = std::find_if(groups.begin(), groups.end(), [&](const auto& group) {
        return same_annotated_variant(group.query, observation.evidence.query);
    });
    if (found != groups.end()) return *found;
    groups.push_back({observation.evidence.query, {}});
    return groups.back();
}

std::string detected_variant_item(const RetrospectiveVariant& group) {
    std::vector<std::string> observations;
    for (const auto* item : group.observations) {
        if (!alternate_seen(item->evidence)) continue;
        observations.push_back(item->bam_name + ": " + evidence_item(item->evidence, false, true));
    }
    return observations.size() == 1 ? observations.front()
                                    : annotated_name(group.query) + " [" + natural_list(observations) + ']';
}

std::string absent_variant_item(const RetrospectiveVariant& group) {
    int reference_reads = 0;
    int samples = 0;
    for (const auto* item : group.observations) {
        reference_reads += item->evidence.counts.reference_reads;
        ++samples;
    }
    return annotated_name(group.query) + " (0 ALT reads across " + std::to_string(samples)
        + (samples == 1 ? " historical sample; " : " historical samples; ")
        + std::to_string(reference_reads) + " total REF reads)";
}

std::string detected_paragraph(const std::vector<RetrospectiveVariant>& variants) {
    std::vector<std::string> labels;
    labels.reserve(variants.size());
    for (const auto& variant : variants) labels.push_back(detected_variant_item(variant));
    const bool plural = variants.size() > 1;
    return "Current variants with prior sub-threshold evidence — An automated review in BAM-Seek of sequence reads from "
        "previous samples from this patient shows that the " + natural_list(labels) + (plural
            ? " variants reported in the current sample were present previously, but at VAFs below the validated threshold for calling variants and, therefore, were not reported at those times. Accordingly, their presence now represents an increase in relative abundance, but not de novo new mutations for this patient."
            : " variant reported in the current sample was present previously, but at a VAF below the validated threshold for calling a variant and, therefore, was not reported at that time. Accordingly, its presence now represents an increase in relative abundance, but not a de novo new mutation for this patient.");
}

std::string absent_paragraph(const std::vector<RetrospectiveVariant>& variants) {
    std::vector<std::string> labels;
    labels.reserve(variants.size());
    for (const auto& variant : variants) labels.push_back(absent_variant_item(variant));
    const bool plural = variants.size() > 1;
    return "Completely new variants — An automated review in BAM-Seek of sequence reads from all previous samples from this "
        "patient shows that the " + natural_list(labels) + (plural
            ? " variants reported in the current sample were not present and, therefore, their presence in the current sample represents new mutations for this patient."
            : " variant reported in the current sample was not present and, therefore, its presence in the current sample represents a new mutation for this patient.");
}

std::string uncovered_paragraph(const std::vector<RetrospectiveVariant>& variants) {
    std::vector<std::string> labels;
    labels.reserve(variants.size());
    for (const auto& variant : variants) labels.push_back(variant_label(variant.query));
    const bool plural = variants.size() > 1;
    return "Not assessable in previous samples — No reads in any previous sample from this patient cover the "
        + natural_list(labels) + (plural
            ? " variants reported in the current sample, so whether they were present previously could not be assessed."
            : " variant reported in the current sample, so whether it was present previously could not be assessed.");
}

std::string lost_paragraph(const std::vector<const VariantEvidence*>& variants) {
    // "Not identified" is reserved for variants with no ALT reads at all; any
    // ALT read means the variant is seen, only below the noise of the assay.
    // With no reads at the position, nothing can be said either way.
    std::vector<std::string> absent_labels;
    std::vector<std::string> low_level_labels;
    std::vector<std::string> uncovered_labels;
    for (const auto* variant : variants) {
        if (variant->counts.depth() == 0) uncovered_labels.push_back(variant_label(variant->query));
        else (alternate_seen(*variant) ? low_level_labels : absent_labels).push_back(evidence_item(*variant, false, true));
    }
    const auto mutations = [](const std::vector<std::string>& labels) {
        return natural_list(labels) + (labels.size() > 1 ? " mutations" : " mutation");
    };
    std::vector<std::string> sentences;
    if (!absent_labels.empty()) {
        sentences.push_back("An automated investigation in BAM-Seek does NOT identify the previously reported "
            + mutations(absent_labels) + '.');
    }
    if (!low_level_labels.empty()) {
        sentences.push_back(std::string(sentences.empty() ? "On automated investigation in BAM-Seek, the" : "The")
            + " previously reported " + mutations(low_level_labels) + (low_level_labels.size() > 1 ? " are" : " is")
            + " seen only below the level of noise of the assay.");
    }
    if (!uncovered_labels.empty()) {
        sentences.push_back(std::string(sentences.empty() ? "On automated investigation in BAM-Seek, no" : "No")
            + " reads in the current sample cover the previously reported " + mutations(uncovered_labels) + ", so "
            + (uncovered_labels.size() > 1 ? "they" : "it") + " could not be assessed.");
    }
    std::string paragraph = "Historical variants not currently called —";
    for (const auto& sentence : sentences) paragraph += ' ' + sentence;
    return paragraph;
}

}  // namespace

bool same_annotated_variant(const VariantQuery& left, const VariantQuery& right) {
    const auto a = trimmed(left);
    const auto b = trimmed(right);
    if (a.contig != b.contig) return false;
    if (a.position == b.position && a.reference == b.reference && a.alternate == b.alternate) return true;
    // One indel can be written at several positions in a repeat, so matching
    // coding notation also joins nearby indels of the same net length. Other
    // variants at different loci stay separate, even with the same protein
    // label: p.? names many splice variants.
    constexpr std::int64_t maximum_shift = 1000;
    const auto net = [](const VariantQuery& query) {
        return static_cast<std::int64_t>(query.alternate.size()) - static_cast<std::int64_t>(query.reference.size());
    };
    return same_nonempty(left.gene, right.gene) && same_nonempty(left.coding_change, right.coding_change)
        && net(a) != 0 && net(a) == net(b)
        && a.position - b.position <= maximum_shift && b.position - a.position <= maximum_shift;
}

std::vector<ClassifiedVariant> classify_variants(
    const std::vector<VariantQuery>& current, const std::vector<VariantQuery>& historical) {
    std::vector<ClassifiedVariant> classified;
    classified.reserve(current.size() + historical.size());
    for (const auto& query : current) add_classified(classified, query, VariantOrigin::current);
    for (const auto& query : historical) add_classified(classified, query, VariantOrigin::historical);
    return classified;
}

std::string comparison_narrative(const std::vector<ComparativeEvidence>& evidence) {
    std::vector<RetrospectiveVariant> current_only;
    std::vector<const VariantEvidence*> lost_from_current;
    for (const auto& item : evidence) {
        if (item.variant_origin == VariantOrigin::both) continue;
        if (!item.bam_is_current && item.variant_origin == VariantOrigin::current) {
            retrospective_group(current_only, item).observations.push_back(&item);
        } else if (item.bam_is_current && item.variant_origin == VariantOrigin::historical) {
            lost_from_current.push_back(&item.evidence);
        }
    }

    std::vector<std::string> paragraphs;
    if (!lost_from_current.empty()) paragraphs.push_back(lost_paragraph(lost_from_current));
    std::vector<RetrospectiveVariant> detected;
    std::vector<RetrospectiveVariant> absent;
    std::vector<RetrospectiveVariant> uncovered;
    for (auto& group : current_only) {
        const bool has_prior_evidence = std::any_of(group.observations.begin(), group.observations.end(), [](const auto* item) {
            return alternate_seen(item->evidence);
        });
        const bool covered = std::any_of(group.observations.begin(), group.observations.end(), [](const auto* item) {
            return item->evidence.counts.depth() > 0;
        });
        (has_prior_evidence ? detected : covered ? absent : uncovered).push_back(std::move(group));
    }
    if (!detected.empty()) paragraphs.push_back(detected_paragraph(detected));
    if (!absent.empty()) paragraphs.push_back(absent_paragraph(absent));
    if (!uncovered.empty()) paragraphs.push_back(uncovered_paragraph(uncovered));

    std::ostringstream joined;
    for (std::size_t index = 0; index < paragraphs.size(); ++index) {
        if (index > 0) joined << "\n\n";
        joined << paragraphs[index];
    }
    return joined.str();
}

std::string phasing_narrative(const std::vector<ComparativePhaseEvidence>& evidence) {
    if (evidence.empty()) return {};
    std::ostringstream output;
    output << "Read-based phasing:";
    for (const auto& item : evidence) {
        const auto& phase = item.evidence;
        const auto sample = item.bam_is_current ? "current sample " : "historical sample ";
        const auto gene = phase.gene.empty() ? std::string("Unannotated") : phase.gene;
        output << "\n" << sample << item.bam_name << ": " << gene << ' '
               << phase_variant_name(phase.first) << " and " << phase_variant_name(phase.second) << ' ';
        switch (phase.classification) {
            case PhaseClassification::cis: output << "are in cis"; break;
            case PhaseClassification::trans: output << "are in trans"; break;
            case PhaseClassification::indeterminate: output << "have indeterminate phase"; break;
            case PhaseClassification::too_far_apart: output << "are too far apart to phase"; break;
        }
        output << " (";
        if (phase.genomic_distance >= 0) output << phase.genomic_distance << " bp apart; ";
        output << phase.counts.informative_molecules() << " informative molecule(s); "
               << "AB=" << phase.counts.alternate_alternate
               << ", Ab=" << phase.counts.alternate_reference
               << ", aB=" << phase.counts.reference_alternate
               << ", ab=" << phase.counts.reference_reference << ").";
        if (!phase.reason.empty()) output << ' ' << phase.reason;
    }
    return output.str();
}

}  // namespace bamseek
