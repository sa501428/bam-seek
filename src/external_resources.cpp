#include <bamseek/external_resources.hpp>

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <optional>
#include <regex>
#include <sstream>
#include <string_view>
#include <unordered_map>

namespace bamseek {
namespace {

constexpr std::string_view franklin_variant_base =
    "https://franklin.genoox.com/clinical-db/variant/snp/";

std::string uppercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](const unsigned char character) {
        return static_cast<char>(std::toupper(character));
    });
    return value;
}

std::string bare_contig(std::string contig) {
    if (contig.size() >= 3 && uppercase(contig.substr(0, 3)) == "CHR") contig.erase(0, 3);
    return contig;
}

bool safe_path_character(const unsigned char character) {
    return std::isalnum(character) || character == '-' || character == '_' || character == '.'
        || character == '~' || character == ':';
}

std::string percent_encode(const std::string_view input) {
    std::ostringstream encoded;
    encoded << std::uppercase << std::hex;
    for (const auto character : input) {
        const auto byte = static_cast<unsigned char>(character);
        if (safe_path_character(byte)) encoded << character;
        else encoded << '%' << std::setw(2) << std::setfill('0') << static_cast<int>(byte);
    }
    return encoded.str();
}

std::string genomic_allele(const VariantQuery& query, const char separator) {
    const auto contig = bare_contig(query.contig);
    return "chr" + contig + separator + std::to_string(query.position + 1) + separator
        + uppercase(query.reference) + separator + uppercase(query.alternate);
}

bool usable_missense_consequence(const VariantQuery& query) {
    const auto type = uppercase(query.variant_type);
    if (type.find("MISSENSE") == std::string::npos || query.gene.empty()) return false;
    static const std::regex protein_change(
        R"(^p\.([A-Za-z*]|[A-Z][a-z]{2})[1-9][0-9]*([A-Za-z*]|[A-Z][a-z]{2})$)");
    return std::regex_match(query.protein_change, protein_change);
}

std::string one_letter_amino_acid(const std::string& amino_acid) {
    if (amino_acid.size() == 1) return uppercase(amino_acid);
    static const std::unordered_map<std::string, std::string> codes{
        {"Ala", "A"}, {"Arg", "R"}, {"Asn", "N"}, {"Asp", "D"}, {"Cys", "C"},
        {"Gln", "Q"}, {"Glu", "E"}, {"Gly", "G"}, {"His", "H"}, {"Ile", "I"},
        {"Leu", "L"}, {"Lys", "K"}, {"Met", "M"}, {"Phe", "F"}, {"Pro", "P"},
        {"Ser", "S"}, {"Thr", "T"}, {"Trp", "W"}, {"Tyr", "Y"}, {"Val", "V"},
        {"Ter", "*"},
    };
    const auto found = codes.find(amino_acid);
    return found == codes.end() ? std::string{} : found->second;
}

struct ProteinLookup {
    std::string alteration;
    bool codon_fallback = false;
};

std::optional<ProteinLookup> cbioportal_protein_lookup(const VariantQuery& query) {
    if (query.gene.empty() || !query.protein_change.starts_with("p.")) return std::nullopt;
    auto change = query.protein_change.substr(2);
    if (change.size() >= 2 && change.front() == '(' && change.back() == ')') {
        change = change.substr(1, change.size() - 2);
    }

    // Exact substitutions and stop changes can be normalized to cBioPortal's
    // conventional one-letter alteration form.
    static const std::regex exact_substitution(
        R"(^([A-Z][a-z]{2}|[A-Za-z*])([1-9][0-9]*)([A-Z][a-z]{2}|[A-Za-z*])$)");
    std::smatch match;
    if (std::regex_match(change, match, exact_substitution)) {
        const auto reference = one_letter_amino_acid(match[1].str());
        const auto alternate = one_letter_amino_acid(match[3].str());
        if (!reference.empty() && !alternate.empty()) {
            return ProteinLookup{reference + match[2].str() + alternate, false};
        }
    }

    // Common single-codon consequences remain useful exact OQL mutation codes.
    static const std::regex exact_single_codon(
        R"(^([A-Z][a-z]{2}|[A-Za-z*])([1-9][0-9]*)(fs(?:Ter|\*)?[0-9]*|del|dup|ins[A-Za-z*]+)$)");
    if (std::regex_match(change, match, exact_single_codon)) {
        const auto reference = one_letter_amino_acid(match[1].str());
        if (!reference.empty()) return ProteinLookup{reference + match[2].str() + match[3].str(), false};
    }

    // Fall back to a codon only when the leading reference amino acid and
    // position are explicit. This deliberately rejects position-only text.
    static const std::regex clear_codon(R"(^([A-Z][a-z]{2}|[A-Za-z*])([1-9][0-9]*).*$)");
    if (std::regex_match(change, match, clear_codon)) {
        const auto reference = one_letter_amino_acid(match[1].str());
        if (!reference.empty()) return ProteinLookup{reference + match[2].str(), true};
    }
    return std::nullopt;
}

ExternalResourceLink varsome(const VariantQuery& query) {
    const auto identifier = genomic_allele(query, ':');
    return {"VarSome", identifier, "General variant evidence and aggregation.",
        "https://varsome.com/variant/hg19/" + percent_encode(identifier), true, {}};
}

ExternalResourceLink genome_nexus(const VariantQuery& query) {
    const auto identifier = grch37_hgvsg(query);
    return {"Genome Nexus", identifier, "Cancer-focused annotation and transcript mapping.",
        "https://www.genomenexus.org/variant/" + percent_encode(identifier), true, {}};
}

ExternalResourceLink oncokb(const VariantQuery& query) {
    const auto identifier = grch37_hgvsg(query);
    return {"OncoKB", identifier,
        "Variant-level information only; no tumor type or tumor-specific actionability is supplied.",
        "https://www.oncokb.org/hgvsg/" + percent_encode(identifier) + "?refGenome=GRCh37", true, {}};
}

ExternalResourceLink spliceai(const VariantQuery& query) {
    const auto identifier = genomic_allele(query, '-');
    return {"SpliceAI Lookup", identifier, "Splice prediction on hg19 (single lookup).",
        "https://spliceailookup.broadinstitute.org/#variant=" + percent_encode(identifier)
            + "&hg=37&bc=basic&distance=500&mask=0&ra=0", true, {}};
}

ExternalResourceLink franklin(const VariantQuery& query) {
    const auto identifier = genomic_allele(query, '-');
    return {"Franklin", identifier, "hg19 clinical knowledge-base lookup.",
        std::string(franklin_variant_base) + percent_encode(identifier), true, {}};
}

ExternalResourceLink protvar(const VariantQuery& query) {
    if (!usable_missense_consequence(query)) {
        return {"ProtVar / AlphaMissense", {},
            "Protein context and AlphaMissense evidence for a usable missense consequence.", {}, false,
            "Requires an explicit missense type, gene, and usable protein change such as p.V600E."};
    }
    const auto identifier = query.gene + ':' + query.protein_change;
    return {"ProtVar / AlphaMissense", identifier,
        "Protein context and AlphaMissense evidence for this missense consequence.",
        "https://www.ebi.ac.uk/ProtVar/search?q=" + percent_encode(identifier), true, {}};
}

ExternalResourceLink gnomad(const VariantQuery& query) {
    const auto identifier = bare_contig(query.contig) + '-' + std::to_string(query.position + 1) + '-'
        + uppercase(query.reference) + '-' + uppercase(query.alternate);
    return {"gnomAD", identifier, "Population frequencies from the GRCh37 gnomAD v2.1.1 dataset.",
        "https://gnomad.broadinstitute.org/variant/" + percent_encode(identifier) + "?dataset=gnomad_r2_1", true, {}};
}

ExternalResourceLink clinvar(const VariantQuery& query) {
    const auto identifier = bare_contig(query.contig) + ':' + std::to_string(query.position + 1) + ':'
        + uppercase(query.reference) + ':' + uppercase(query.alternate) + "(GRCh37)";
    return {"ClinVar", identifier, "Clinical variant classifications and submitted evidence.",
        "https://www.ncbi.nlm.nih.gov/clinvar/?term=" + percent_encode(identifier), true, {}};
}

ExternalResourceLink cbioportal(const VariantQuery& query) {
    const auto protein = cbioportal_protein_lookup(query);
    if (!protein) {
        return {"cBioPortal", {}, "Cross-cancer cohort observations for a protein alteration.", {}, false,
            "Requires a gene and usable protein change with a clear amino-acid position."};
    }
    const auto oql = query.gene + ":MUT=" + protein->alteration;
    const auto note = protein->codon_fallback
        ? "Cross-cancer observations at this codon (codon fallback); no tumor type is supplied."
        : "Cross-cancer observations for this protein alteration; no tumor type is supplied.";
    return {"cBioPortal", oql, note,
        "https://www.cbioportal.org/ln?q=" + percent_encode(oql), true, {}};
}

ExternalResourceLink pubmed(const VariantQuery& query) {
    const auto identifier = !query.gene.empty() && !query.protein_change.empty()
        ? query.gene + ' ' + query.protein_change
        : grch37_hgvsg(query);
    return {"PubMed literature search", identifier,
        "Literature search for this structured variant identifier; results are not curated variant evidence.",
        "https://pubmed.ncbi.nlm.nih.gov/?term=" + percent_encode(identifier), true, {}};
}

}  // namespace

std::string external_variant_identifier(const VariantQuery& query) {
    return "chr" + bare_contig(query.contig) + ':' + std::to_string(query.position + 1) + ' '
        + uppercase(query.reference) + '>' + uppercase(query.alternate);
}

std::string grch37_hgvsg(const VariantQuery& query) {
    const auto contig = bare_contig(query.contig);
    const auto reference = uppercase(query.reference);
    const auto alternate = uppercase(query.alternate);
    const auto one_based = query.position + 1;
    if (reference.size() == 1 && alternate.size() == 1) {
        return contig + ":g." + std::to_string(one_based) + reference + '>' + alternate;
    }

    std::size_t prefix = 0;
    while (prefix < reference.size() && prefix < alternate.size()
        && reference[prefix] == alternate[prefix]) ++prefix;
    std::size_t suffix = 0;
    while (suffix < reference.size() - prefix && suffix < alternate.size() - prefix
        && reference[reference.size() - suffix - 1] == alternate[alternate.size() - suffix - 1]) ++suffix;
    const auto removed = reference.substr(prefix, reference.size() - prefix - suffix);
    const auto inserted = alternate.substr(prefix, alternate.size() - prefix - suffix);
    const auto start = one_based + static_cast<std::int64_t>(prefix);
    const auto end = start + static_cast<std::int64_t>(removed.size()) - 1;
    const auto coordinate = removed.size() <= 1 ? std::to_string(start)
        : std::to_string(start) + '_' + std::to_string(end);
    if (removed.empty()) {
        return contig + ":g." + std::to_string(start - 1) + '_' + std::to_string(start) + "ins" + inserted;
    }
    if (inserted.empty()) return contig + ":g." + coordinate + "del";
    return contig + ":g." + coordinate + "delins" + inserted;
}

std::vector<ExternalResourceLink> external_resource_links(const VariantQuery& query) {
    return {varsome(query), genome_nexus(query), oncokb(query), spliceai(query), franklin(query),
        protvar(query), gnomad(query), clinvar(query), cbioportal(query), pubmed(query)};
}

}  // namespace bamseek
