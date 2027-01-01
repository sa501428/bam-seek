#include <bamseek/comparison.hpp>

#include <algorithm>
#include <cctype>
#include <map>
#include <numeric>
#include <sstream>
#include <string_view>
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

VariantQuery normalized(const VariantQuery& query) {
    auto result = query;
    result.contig = contig_key(query.contig);
    result.reference = uppercase(query.reference);
    result.alternate = uppercase(query.alternate);
    return trimmed_alleles(std::move(result));
}

enum class SameIndel { no, possible, proven };
constexpr std::int64_t maximum_shift = 1000;

// Whether two trimmed alleles on one contig are the same insertion or deletion
// written at two positions of a repeat. That needs the reference between them
// to repeat the inserted or deleted sequence. The REF alleles give some of it:
// a base that breaks the repeat rules it out, and only a fully known stretch
// proves it.
SameIndel same_indel(VariantQuery left, VariantQuery right) {
    if (right.position < left.position) std::swap(left, right);
    const auto shift = right.position - left.position;
    const auto anchored = [](const VariantQuery& query, const bool insertion) {
        const auto& shorter = insertion ? query.reference : query.alternate;
        const auto& longer = insertion ? query.alternate : query.reference;
        return shorter.size() == 1 && longer.size() > 1 && longer.front() == shorter.front();
    };
    const bool insertion = left.alternate.size() > left.reference.size();
    if (shift < 1 || shift > maximum_shift || !anchored(left, insertion) || !anchored(right, insertion)) return SameIndel::no;
    const auto unit = (insertion ? left.alternate : left.reference).substr(1);
    const auto other_unit = (insertion ? right.alternate : right.reference).substr(1);
    if (unit.size() != other_unit.size()) return SameIndel::no;
    const auto length = static_cast<std::int64_t>(unit.size());
    const auto repeated = [&](const std::int64_t offset) { return unit[static_cast<std::size_t>(offset % length)]; };
    for (std::int64_t i = 0; i < length; ++i) {
        if (other_unit[static_cast<std::size_t>(i)] != repeated(shift + i)) return SameIndel::no;
    }
    std::map<std::int64_t, char> known;
    for (const auto* query : {&left, &right}) {
        for (std::size_t i = 0; i < query->reference.size(); ++i) {
            const auto [base, added] = known.emplace(query->position + static_cast<std::int64_t>(i), query->reference[i]);
            if (!added && base->second != query->reference[i]) return SameIndel::no;
        }
    }
    auto result = SameIndel::proven;
    for (std::int64_t offset = 0; offset < shift + (insertion ? 0 : length); ++offset) {
        const auto base = known.find(left.position + 1 + offset);
        if (base == known.end()) result = SameIndel::possible;
        else if (base->second != repeated(offset)) return SameIndel::no;
    }
    return result;
}

std::string without_version(const std::string& transcript) {
    return transcript.substr(0, transcript.find('.'));
}

void merge_metadata(VariantQuery& target, const VariantQuery& source) {
    if (target.gene.empty()) target.gene = source.gene;
    if (target.transcript.empty()) target.transcript = source.transcript;
    if (target.coding_change.empty()) target.coding_change = source.coding_change;
    if (target.protein_change.empty()) target.protein_change = source.protein_change;
    if (target.variant_type.empty()) target.variant_type = source.variant_type;
}

SameIndel sequence_match(const VariantQuery& a, const VariantQuery& b) {
    if (a.contig != b.contig) return SameIndel::no;
    if (a.position == b.position && a.reference == b.reference && a.alternate == b.alternate) return SameIndel::proven;
    if (a.reference.size() == a.alternate.size() || b.reference.size() == b.alternate.size()) return SameIndel::no;
    return same_indel(a, b);
}

bool matching_annotation(const VariantQuery& left, const VariantQuery& right) {
    // Coding notation identifies an event only within one transcript.
    return same_nonempty(left.gene, right.gene) && same_nonempty(left.coding_change, right.coding_change)
        && same_nonempty(without_version(left.transcript), without_version(right.transcript));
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

std::string location(const VariantQuery& query) {
    return query.contig + ':' + std::to_string(query.position + 1) + ' ' + query.reference + '>' + query.alternate;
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
    return location(query);
}

std::string phase_variant_name(const VariantQuery& query) {
    if (!query.coding_change.empty()) return query.coding_change;
    if (!query.protein_change.empty()) return query.protein_change;
    return location(query);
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
    } else if (!alternate_evidence && counts.alternate_reads_outside_vaf > 0) {
        // Such as a duplication about as long as the reads, which no read can show to be absent.
        const auto outside = counts.alternate_reads_outside_vaf;
        details.push_back(std::to_string(outside) + " ALT read" + (outside == 1 ? "" : "s") + " not comparable with REF");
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
    return evidence.counts.alternate_reads > 0 || evidence.counts.alternate_reads_outside_vaf > 0
        || (evidence.molecule_counts_available && evidence.counts.alternate_molecules > 0);
}

// Whether a sample can say anything about a variant: OTHER reads, which support
// neither allele, cannot show that it is absent.
bool informative(const ComparativeEvidence& item) {
    return item.evaluated && item.evidence.counts.informative_read_depth() > 0;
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
        if (!item->evaluated || !alternate_seen(item->evidence)) continue;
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

std::string partial_variant_item(const RetrospectiveVariant& group) {
    int reference_reads = 0;
    std::size_t samples = 0;
    std::vector<std::string> unassessed;
    for (const auto* item : group.observations) {
        if (!informative(*item)) {
            unassessed.push_back(item->bam_name);
            continue;
        }
        reference_reads += item->evidence.counts.reference_reads;
        ++samples;
    }
    return annotated_name(group.query) + " (0 ALT reads across " + std::to_string(samples) + " of "
        + std::to_string(group.observations.size()) + " historical samples; " + std::to_string(reference_reads)
        + " total REF reads; not assessable in " + natural_list(unassessed) + ')';
}

std::string unsupported_variant_item(const RetrospectiveVariant& group) {
    int other_reads = 0;
    std::vector<std::string> unevaluated;
    for (const auto* item : group.observations) {
        if (item->evaluated) other_reads += item->evidence.counts.other_reads;
        else unevaluated.push_back(item->bam_name);
    }
    std::string details;
    if (other_reads > 0) {
        details = std::to_string(other_reads) + (other_reads == 1 ? " read" : " reads") + " supporting neither allele";
    }
    if (!unevaluated.empty()) {
        if (!details.empty()) details += "; ";
        details += "not evaluated in " + natural_list(unevaluated);
    }
    return annotated_name(group.query) + " (" + details + ')';
}

std::string detected_paragraph(const std::vector<RetrospectiveVariant>& variants) {
    std::vector<std::string> labels;
    labels.reserve(variants.size());
    for (const auto& variant : variants) labels.push_back(detected_variant_item(variant));
    // State the evidence only: no calling threshold or change in VAF is assessed here.
    return "Current variants with prior ALT evidence — An automated review in BAM-Seek of sequence reads from "
        "previous samples from this patient finds prior ALT evidence for the " + natural_list(labels)
        + (variants.size() > 1 ? " variants" : " variant") + " reported in the current sample.";
}

std::string absent_paragraph(const std::vector<RetrospectiveVariant>& variants) {
    std::vector<std::string> labels;
    labels.reserve(variants.size());
    for (const auto& variant : variants) labels.push_back(absent_variant_item(variant));
    return "No prior ALT reads observed — BAM-Seek found REF reads and no ALT reads in every historical sample for "
        + natural_list(labels) + '.';
}

std::string partial_paragraph(const std::vector<RetrospectiveVariant>& variants) {
    std::vector<std::string> labels;
    labels.reserve(variants.size());
    for (const auto& variant : variants) labels.push_back(partial_variant_item(variant));
    return "Incomplete historical evidence — BAM-Seek found no ALT reads in the assessable historical samples for "
        + natural_list(labels) + '.';
}

std::string unassessable_paragraph(
    const std::vector<RetrospectiveVariant>& uncovered, const std::vector<RetrospectiveVariant>& unsupported,
    const std::vector<RetrospectiveVariant>& unevaluated) {
    const auto ending = [](const std::size_t count) {
        return count > 1
            ? " variants reported in the current sample, so whether they were present previously could not be assessed."
            : " variant reported in the current sample, so whether it was present previously could not be assessed.";
    };
    std::string paragraph = "Not assessable in previous samples —";
    std::vector<std::string> labels;
    for (const auto& variant : uncovered) labels.push_back(variant_label(variant.query));
    if (!labels.empty()) {
        paragraph += " No usable reads in any previous sample from this patient cover the " + natural_list(labels) + ending(labels.size());
    }
    labels.clear();
    for (const auto& variant : unsupported) labels.push_back(unsupported_variant_item(variant));
    if (!labels.empty()) {
        paragraph += " No read in the evaluated previous samples supports REF or ALT for the " + natural_list(labels)
            + ending(labels.size());
    }
    labels.clear();
    for (const auto& variant : unevaluated) labels.push_back(unsupported_variant_item(variant));
    if (!labels.empty()) {
        paragraph += " No previous sample could be evaluated for the " + natural_list(labels)
            + ending(labels.size());
    }
    return paragraph;
}

std::string lost_paragraph(const std::vector<const ComparativeEvidence*>& variants) {
    // "Not identified" is reserved for variants with REF reads and no ALT reads;
    // any ALT read or molecule is reported as ALT evidence, with its counts.
    // With no REF or ALT reads at the position, nothing can be said either way.
    std::vector<std::string> absent_labels;
    std::vector<std::string> detected_labels;
    std::vector<std::string> uncovered_labels;
    std::vector<std::string> unsupported_labels;
    std::vector<std::string> unevaluated_labels;
    for (const auto* item : variants) {
        const auto& variant = item->evidence;
        if (!item->evaluated) unevaluated_labels.push_back(variant_label(variant.query));
        else if (variant.counts.depth() == 0 && !alternate_seen(variant)) uncovered_labels.push_back(variant_label(variant.query));
        else if (alternate_seen(variant)) detected_labels.push_back(evidence_item(variant, false, true));
        else if (!informative(*item)) unsupported_labels.push_back(variant_label(variant.query));
        else absent_labels.push_back(evidence_item(variant, false, true));
    }
    const auto mutations = [](const std::vector<std::string>& labels) {
        return natural_list(labels) + (labels.size() > 1 ? " mutations" : " mutation");
    };
    std::vector<std::string> sentences;
    const auto opening = [&sentences](const std::string& word) {
        if (!sentences.empty()) return std::string(1, static_cast<char>(std::toupper(static_cast<unsigned char>(word[0])))) + word.substr(1);
        return "On automated investigation in BAM-Seek, " + word;
    };
    if (!absent_labels.empty()) {
        sentences.push_back("An automated investigation in BAM-Seek does NOT identify the previously reported "
            + mutations(absent_labels) + '.');
    }
    if (!detected_labels.empty()) {
        sentences.push_back(opening("the") + " previously reported " + mutations(detected_labels)
            + (detected_labels.size() > 1 ? " have" : " has") + " ALT evidence in the current sample.");
    }
    if (!uncovered_labels.empty()) {
        sentences.push_back(opening("no") + " usable reads in the current sample cover the previously reported "
            + mutations(uncovered_labels) + ", so " + (uncovered_labels.size() > 1 ? "they" : "it") + " could not be assessed.");
    }
    if (!unsupported_labels.empty()) {
        sentences.push_back(opening("the") + " reads in the current sample support neither REF nor ALT for the previously reported "
            + mutations(unsupported_labels) + ", so " + (unsupported_labels.size() > 1 ? "they" : "it") + " could not be assessed.");
    }
    if (!unevaluated_labels.empty()) {
        sentences.push_back(opening("the") + " previously reported " + mutations(unevaluated_labels)
            + " could not be evaluated in the current sample.");
    }
    std::string paragraph = "Historical variants not currently called —";
    for (const auto& sentence : sentences) paragraph += ' ' + sentence;
    return paragraph;
}

// Adds the position and alleles to the part of the annotation that names the variant.
void add_location(VariantQuery& query) {
    auto& name = !query.coding_change.empty() ? query.coding_change
        : !query.protein_change.empty() ? query.protein_change : query.gene;
    if (!name.empty()) name += " at " + location(query);
}

// Different variants can share a gene and coding change, as on two transcripts.
// Returns the evidence with such names made distinct, or nothing if all are.
std::vector<ComparativeEvidence> with_distinct_names(const std::vector<ComparativeEvidence>& evidence) {
    const auto name = [](const ComparativeEvidence& item) { return uppercase(annotated_name(item.evidence.query)); };
    std::map<std::string, std::vector<VariantQuery>> named;
    bool repeated = false;
    for (const auto& item : evidence) {
        auto& variants = named[name(item)];
        const auto& query = item.evidence.query;
        if (std::none_of(variants.begin(), variants.end(), [&](const auto& other) { return same_annotated_variant(other, query); })) {
            variants.push_back(query);
        }
        repeated = repeated || variants.size() > 1;
    }
    if (!repeated) return {};
    auto renamed = evidence;
    for (auto& item : renamed) {
        if (named.at(name(item)).size() > 1) add_location(item.evidence.query);
    }
    return renamed;
}

}  // namespace

bool same_annotated_variant(const VariantQuery& left, const VariantQuery& right) {
    const auto match = sequence_match(normalized(left), normalized(right));
    return match == SameIndel::proven || (match == SameIndel::possible && matching_annotation(left, right));
}

std::vector<ClassifiedVariant> classify_variants(
    const std::vector<VariantQuery>& current, const std::vector<VariantQuery>& historical) {
    struct Entry {
        ClassifiedVariant variant;
        VariantQuery allele;
        std::size_t first;
    };
    std::vector<Entry> inputs;
    inputs.reserve(current.size() + historical.size());
    for (const auto& q : current) inputs.push_back({{q, VariantOrigin::current}, normalized(q), inputs.size()});
    for (const auto& q : historical) inputs.push_back({{q, VariantOrigin::historical}, normalized(q), inputs.size()});
    const auto rank = [](const Entry& entry) {
        const auto& q = entry.variant.query;
        return std::tuple(entry.allele.position, q.reference.size(), q.position, std::string_view(q.contig),
                          std::string_view(q.reference), std::string_view(q.alternate));
    };
    std::stable_sort(inputs.begin(), inputs.end(), [&](const auto& a, const auto& b) { return rank(a) < rank(b); });

    // A middle spelling can prove two shifts even when the endpoints alone
    // cannot. Keep every spelling until all sequence-proven links are joined.
    std::vector<std::size_t> group(inputs.size());
    std::iota(group.begin(), group.end(), 0);
    for (std::size_t i = 0; i < inputs.size(); ++i) {
        const auto& a = inputs[i].allele;
        for (std::size_t j = i + 1; j < inputs.size(); ++j) {
            const auto& b = inputs[j].allele;
            if (b.position - a.position > maximum_shift) break;
            if (group[i] == group[j] || sequence_match(a, b) != SameIndel::proven) continue;
            const auto from = std::max(group[i], group[j]);
            const auto to = std::min(group[i], group[j]);
            std::replace(group.begin(), group.end(), from, to);
        }
    }

    // The annotation known for each group, held by its leftmost spelling.
    std::vector<VariantQuery> known;
    known.reserve(inputs.size());
    for (const auto& input : inputs) known.push_back(input.variant.query);
    for (std::size_t i = 0; i < inputs.size(); ++i) {
        if (group[i] != i) merge_metadata(known[group[i]], known[i]);
    }
    // Apply the weaker annotation rule only to representatives, so uncertain
    // shifts cannot chain beyond the permitted distance.
    std::vector<std::size_t> representatives;
    for (std::size_t i = 0; i < inputs.size(); ++i) {
        if (group[i] != i) continue;
        const auto& allele = inputs[i].allele;
        const auto match = std::find_if(representatives.begin(), representatives.end(), [&](const std::size_t other) {
            return allele.position - inputs[other].allele.position <= maximum_shift
                && matching_annotation(known[other], known[i])
                && sequence_match(inputs[other].allele, allele) == SameIndel::possible;
        });
        if (match == representatives.end()) {
            representatives.push_back(i);
            continue;
        }
        merge_metadata(known[*match], known[i]);
        std::replace(group.begin(), group.end(), i, *match);
    }

    // Show each group as the current list wrote it, so that a historical
    // spelling never replaces a current position or label.
    std::map<std::size_t, Entry> shown;
    for (const auto origin : {VariantOrigin::current, VariantOrigin::historical}) {
        for (std::size_t i = 0; i < inputs.size(); ++i) {
            if (inputs[i].variant.origin != origin) continue;
            const auto [found, added] = shown.try_emplace(group[i], inputs[i]);
            if (added) continue;
            auto& entry = found->second;
            merge_metadata(entry.variant.query, inputs[i].variant.query);
            if (entry.variant.origin != origin) entry.variant.origin = VariantOrigin::both;
            entry.first = std::min(entry.first, inputs[i].first);
        }
    }
    std::vector<Entry> ordered;
    for (auto& [id, entry] : shown) ordered.push_back(std::move(entry));
    std::sort(ordered.begin(), ordered.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<ClassifiedVariant> classified;
    for (auto& entry : ordered) classified.push_back(std::move(entry.variant));
    return classified;
}

std::string comparison_narrative(const std::vector<ComparativeEvidence>& submitted) {
    const auto renamed = with_distinct_names(submitted);
    const auto& evidence = renamed.empty() ? submitted : renamed;
    std::vector<RetrospectiveVariant> current_only;
    std::vector<const ComparativeEvidence*> lost_from_current;
    for (const auto& item : evidence) {
        if (item.variant_origin == VariantOrigin::both) continue;
        if (!item.bam_is_current && item.variant_origin == VariantOrigin::current) {
            retrospective_group(current_only, item).observations.push_back(&item);
        } else if (item.bam_is_current && item.variant_origin == VariantOrigin::historical) {
            lost_from_current.push_back(&item);
        }
    }

    std::vector<std::string> paragraphs;
    if (!lost_from_current.empty()) paragraphs.push_back(lost_paragraph(lost_from_current));
    std::vector<RetrospectiveVariant> detected;
    std::vector<RetrospectiveVariant> absent;
    std::vector<RetrospectiveVariant> partial;
    std::vector<RetrospectiveVariant> uncovered;
    std::vector<RetrospectiveVariant> unsupported;
    std::vector<RetrospectiveVariant> unevaluated;
    std::vector<std::string> skipped;
    for (auto& group : current_only) {
        const auto& samples = group.observations;
        if (std::all_of(samples.begin(), samples.end(), [](const auto* item) { return item->skipped; })) {
            skipped.push_back(variant_label(group.query));
            continue;
        }
        const auto assessed = std::count_if(samples.begin(), samples.end(), [](const auto* item) { return informative(*item); });
        const bool has_prior_evidence = std::any_of(samples.begin(), samples.end(), [](const auto* item) {
            return item->evaluated && alternate_seen(item->evidence);
        });
        const auto evaluated = std::count_if(samples.begin(), samples.end(), [](const auto* item) {
            return item->evaluated;
        });
        const bool no_reads = std::all_of(samples.begin(), samples.end(), [](const auto* item) {
            return item->evidence.counts.depth() == 0;
        });
        auto& category = has_prior_evidence ? detected
            : assessed == static_cast<std::ptrdiff_t>(samples.size()) ? absent
            : assessed > 0 ? partial
            : evaluated == 0 ? unevaluated
            : evaluated == static_cast<std::ptrdiff_t>(samples.size()) && no_reads ? uncovered : unsupported;
        category.push_back(std::move(group));
    }
    if (!detected.empty()) paragraphs.push_back(detected_paragraph(detected));
    if (!absent.empty()) paragraphs.push_back(absent_paragraph(absent));
    if (!partial.empty()) paragraphs.push_back(partial_paragraph(partial));
    if (!uncovered.empty() || !unsupported.empty() || !unevaluated.empty()) {
        paragraphs.push_back(unassessable_paragraph(uncovered, unsupported, unevaluated));
    }
    if (!skipped.empty()) {
        paragraphs.push_back("Not looked up in previous samples — BAM-Seek did not search the previous samples for the "
            + natural_list(skipped) + (skipped.size() > 1 ? " variants" : " variant")
            + ", because the current sample has too few ALT molecules (see Settings).");
    }
    std::vector<std::string> mismatched;
    for (const auto& item : evidence) {
        const auto& counts = item.evidence.counts;
        // With no REF or ALT read at all, the paragraphs above say so.
        if (!item.evaluated || !counts.mostly_neither_allele() || counts.informative_read_depth() == 0) continue;
        mismatched.push_back(annotated_name(item.evidence.query) + " in " + item.bam_name + " (" + std::to_string(counts.other_reads)
            + " of " + std::to_string(counts.depth()) + " reads)");
    }
    if (!mismatched.empty()) {
        paragraphs.push_back("Check before use — Most reads match neither REF nor ALT for " + natural_list(mismatched)
            + ". The genome build, position, or REF allele may be wrong, or the sample may carry another variant there.");
    }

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
        auto first = phase_variant_name(phase.first);
        auto second = phase_variant_name(phase.second);
        if (uppercase(first) == uppercase(second)) {
            first += " at " + location(phase.first);
            second += " at " + location(phase.second);
        }
        output << "\n" << sample << item.bam_name << ": " << gene << ' ' << first << " and " << second << ' ';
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
