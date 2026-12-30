#include <bamseek/query.hpp>

#include <algorithm>
#include <cctype>
#include <charconv>
#include <fstream>
#include <limits>
#include <optional>
#include <sstream>
#include <string_view>

namespace bamseek {
namespace {

std::string trim(std::string value) {
    const auto first = value.find_first_not_of(" \t\r");
    if (first == std::string::npos) return {};
    const auto last = value.find_last_not_of(" \t\r");
    return value.substr(first, last - first + 1);
}

std::string uppercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return value;
}

bool parse_positive(std::string_view text, std::int64_t& result) {
    std::string stripped;
    stripped.reserve(text.size());
    for (const char character : text) if (character != ',') stripped += character;
    const auto [end, error] = std::from_chars(stripped.data(), stripped.data() + stripped.size(), result);
    return error == std::errc{} && end == stripped.data() + stripped.size() && result > 0;
}

bool valid_allele(const std::string& allele) {
    return !allele.empty() && std::all_of(allele.begin(), allele.end(), [](unsigned char c) {
        return c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'N';
    });
}

bool supported_alleles(const std::string& reference, const std::string& alternate) {
    if (!valid_allele(reference) || !valid_allele(alternate)) return false;
    // Any shape is accepted: SNVs, MNPs, anchored indels, and complex or
    // unanchored changes such as delins (the evidence engine compares read
    // sequence for those).
    return reference != alternate && reference.size() <= 10000 && alternate.size() <= 10000;
}

bool safe_position(const std::int64_t one_based_position) {
    return one_based_position <= std::numeric_limits<std::int64_t>::max() - 20000;
}

std::vector<std::string> split_tabs(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    while (start <= line.size()) {
        const auto tab = line.find('\t', start);
        fields.push_back(trim(line.substr(start, tab == std::string::npos ? tab : tab - start)));
        if (tab == std::string::npos) break;
        start = tab + 1;
    }
    return fields;
}

std::string join_columns(const std::vector<std::string>& columns, const std::size_t start) {
    std::string joined;
    for (std::size_t i = start; i < columns.size(); ++i) {
        if (!joined.empty()) joined += ' ';
        joined += columns[i];
    }
    return joined;
}

std::string join_columns(const std::vector<std::string>& columns, const std::size_t start, const std::size_t end) {
    std::string joined;
    for (std::size_t i = start; i < end; ++i) {
        if (!joined.empty()) joined += ' ';
        joined += columns[i];
    }
    return joined;
}

bool starts_with_case_insensitive(const std::string& value, const std::string_view prefix) {
    if (value.size() < prefix.size()) return false;
    for (std::size_t i = 0; i < prefix.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(value[i]))
            != std::tolower(static_cast<unsigned char>(prefix[i]))) return false;
    }
    return true;
}

bool looks_like_transcript(const std::string& value) {
    const auto upper = uppercase(value);
    return upper.starts_with("ENST") || upper.starts_with("ENSMUST") || upper.starts_with("NM_")
        || upper.starts_with("NR_") || upper.starts_with("XM_") || upper.starts_with("XR_")
        || upper.starts_with("LRG_");
}

struct ReportRowParse {
    bool recognized = false;
    std::optional<VariantQuery> variant;
    std::string error;
};

ReportRowParse parse_igv_report_row(const std::string& line, const std::vector<std::string>& original_columns) {
    ReportRowParse parsed;
    if (original_columns.empty()) return parsed;
    const bool has_igv_prefix = uppercase(original_columns.front()) == "IGV";
    const std::size_t offset = has_igv_prefix ? 1 : 0;
    if (original_columns.size() <= offset + 1) {
        parsed.recognized = has_igv_prefix;
        return parsed;
    }

    std::int64_t one_based_position{};
    if (!parse_positive(original_columns[offset + 1], one_based_position)) {
        if (has_igv_prefix) {
            parsed.recognized = true;
            parsed.error = "IGV report row has an invalid genomic position";
        }
        return parsed;
    }

    std::size_t coding_index = original_columns.size();
    for (std::size_t i = offset + 3; i < original_columns.size(); ++i) {
        if (coding_index == original_columns.size() && starts_with_case_insensitive(original_columns[i], "c.")) {
            coding_index = i;
            break;
        }
    }
    if (coding_index == original_columns.size()) {
        if (has_igv_prefix) {
            parsed.recognized = true;
            parsed.error = "IGV report row requires c. notation";
        }
        return parsed;
    }

    parsed.recognized = true;
    std::size_t allele_index = coding_index + 1;
    std::string protein_change;
    if (allele_index < original_columns.size()
        && starts_with_case_insensitive(original_columns[allele_index], "p.")) {
        protein_change = original_columns[allele_index++];
    } else if (allele_index < original_columns.size() && original_columns[allele_index].empty()) {
        // Tabular reports retain an empty protein-change column for intronic and
        // splice variants. Skip that placeholder without shifting REF and ALT.
        ++allele_index;
    }
    if (!safe_position(one_based_position) || original_columns.size() <= allele_index + 1
        || coding_index <= offset + 3) {
        parsed.error = "IGV report row requires chromosome, position, gene, type, c. notation, REF, and ALT";
        return parsed;
    }

    std::size_t type_start = offset + 3;
    std::string transcript;
    if (type_start < coding_index && looks_like_transcript(original_columns[type_start])) {
        transcript = original_columns[type_start++];
    }
    const auto variant_type = join_columns(original_columns, type_start, coding_index);
    const auto reference = uppercase(original_columns[allele_index]);
    const auto alternate = uppercase(original_columns[allele_index + 1]);
    if (variant_type.empty() || !supported_alleles(reference, alternate)) {
        parsed.error = "IGV report REF/ALT is invalid; both must be different A/C/G/T/N alleles";
        return parsed;
    }

    parsed.variant = VariantQuery{line, original_columns[offset], one_based_position - 1, reference, alternate,
        original_columns[offset + 2], transcript, original_columns[coding_index], protein_change, variant_type};
    return parsed;
}

struct ClinicalInput {
    std::string gene;
    std::string transcript;
    std::string coding_change;
    std::string protein_change;
    std::size_t consumed{};
};

std::optional<ClinicalInput> parse_clinical_prefix(const std::vector<std::string>& columns) {
    if (columns.size() < 2) return std::nullopt;
    ClinicalInput input;
    input.gene = columns[0];
    std::size_t index = 1;
    const auto coding_separator = columns[index].find(":c.");
    if (coding_separator != std::string::npos) {
        input.transcript = columns[index].substr(0, coding_separator);
        input.coding_change = columns[index].substr(coding_separator + 1);
        ++index;
    } else if (columns[index].starts_with("c.")) {
        input.coding_change = columns[index++];
    } else if (index + 1 < columns.size() && columns[index + 1].starts_with("c.")) {
        input.transcript = columns[index++];
        input.coding_change = columns[index++];
    } else {
        return std::nullopt;
    }
    if (index < columns.size() && columns[index].starts_with("p.")) input.protein_change = columns[index++];
    input.consumed = index;
    return input;
}

bool clinical_mapping_matches(const ClinicalVariantMapping& mapping, const ClinicalInput& input) {
    if (uppercase(mapping.gene) != uppercase(input.gene) || mapping.coding_change != input.coding_change) return false;
    if (!input.transcript.empty() && mapping.transcript != input.transcript) return false;
    return input.protein_change.empty() || mapping.protein_change.empty() || mapping.protein_change == input.protein_change;
}

}  // namespace

igv::GenomicInterval VariantQuery::query_window(const std::int64_t padding) const {
    return {contig, std::max<std::int64_t>(0, position - padding), position + static_cast<std::int64_t>(reference.size()) + padding};
}

VariantQuery trimmed_alleles(VariantQuery query) {
    auto& reference = query.reference;
    auto& alternate = query.alternate;
    while (reference.size() > 1 && alternate.size() > 1 && reference.back() == alternate.back()) {
        reference.pop_back();
        alternate.pop_back();
    }
    std::size_t shared = 0;
    while (shared + 1 < std::min(reference.size(), alternate.size()) && reference[shared] == alternate[shared]) ++shared;
    reference.erase(0, shared);
    alternate.erase(0, shared);
    query.position += static_cast<std::int64_t>(shared);
    return query;
}

ParsedQueries parse_queries(const std::string& text, const std::vector<ClinicalVariantMapping>& clinical_mappings) {
    ParsedQueries result;
    std::istringstream lines(text);
    std::string raw_line;
    int line_number = 0;
    while (std::getline(lines, raw_line)) {
        ++line_number;
        if (result.queries.size() + result.errors.size() >= 10000) {
            result.errors.push_back("Input is limited to 10,000 query lines per batch");
            break;
        }
        const auto line = trim(raw_line);
        if (line.empty() || line.starts_with('#')) continue;
        // Report rows flagged NOCALL anywhere (any column, any case) are not
        // variants to look up: drop them silently.
        if (uppercase(line).find("NOCALL") != std::string::npos) continue;
        std::istringstream fields(line);
        std::vector<std::string> columns;
        for (std::string column; fields >> column;) columns.push_back(column);
        // Lone IGV and Add cells are report buttons copied with the rows.
        if (columns.size() == 1 && (uppercase(columns.front()) == "IGV" || uppercase(columns.front()) == "ADD")) continue;
        // Preserve empty tab-separated fields (notably a blank protein-change
        // column) while continuing to accept whitespace-delimited report rows.
        auto report_columns = line.find('\t') == std::string::npos ? columns : split_tabs(line);
        if (!report_columns.empty() && starts_with_case_insensitive(report_columns.front(), "IGV ")) {
            const auto contig = trim(report_columns.front().substr(4));
            report_columns.front() = "IGV";
            report_columns.insert(report_columns.begin() + 1, contig);
        }
        const auto report_row = parse_igv_report_row(line, report_columns);
        if (report_row.recognized) {
            if (report_row.variant) result.queries.emplace_back(*report_row.variant);
            else if (!report_row.error.empty()) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": " + report_row.error);
            }
            continue;
        }
        const auto genomic_hgvs = line.find(":g.");
        if (columns.size() == 1 && genomic_hgvs != std::string::npos) {
            const auto contig = line.substr(0, genomic_hgvs);
            const auto change = line.substr(genomic_hgvs + 3);
            const auto allele_start = change.find_first_of("ACGTNacgtn");
            const auto arrow = change.find('>', allele_start);
            std::int64_t one_based_position{};
            if (allele_start == std::string::npos || arrow == std::string::npos
                || !parse_positive(change.substr(0, allele_start), one_based_position) || !safe_position(one_based_position)) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": invalid genomic HGVS substitution");
                continue;
            }
            const auto reference = uppercase(change.substr(allele_start, arrow - allele_start));
            const auto alternate = uppercase(change.substr(arrow + 1));
            if (!supported_alleles(reference, alternate)) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": unsupported genomic HGVS allele");
                continue;
            }
            result.queries.emplace_back(VariantQuery{line, contig, one_based_position - 1, reference, alternate, {}, {}, {}, {}, {}});
            continue;
        }
        if (const auto clinical = parse_clinical_prefix(columns)) {
            if (clinical->consumed < columns.size()) {
                const auto genomic_text = join_columns(columns, clinical->consumed);
                auto genomic = parse_queries(genomic_text);
                if (genomic.errors.empty() && genomic.queries.size() == 1 && std::holds_alternative<VariantQuery>(genomic.queries.front())) {
                    auto variant = std::get<VariantQuery>(std::move(genomic.queries.front()));
                    variant.source_text = line;
                    variant.gene = clinical->gene;
                    variant.transcript = clinical->transcript;
                    variant.coding_change = clinical->coding_change;
                    variant.protein_change = clinical->protein_change;
                    result.queries.emplace_back(std::move(variant));
                } else {
                    result.errors.push_back("Line " + std::to_string(line_number) + ": clinical notation must be followed by one genomic variant");
                }
                continue;
            }
            std::vector<const ClinicalVariantMapping*> matches;
            for (const auto& mapping : clinical_mappings) {
                if (clinical_mapping_matches(mapping, *clinical)) matches.push_back(&mapping);
            }
            if (matches.size() == 1) {
                const auto& mapping = *matches.front();
                result.queries.emplace_back(VariantQuery{line, mapping.contig, mapping.position, mapping.reference, mapping.alternate,
                    clinical->gene, clinical->transcript.empty() ? mapping.transcript : clinical->transcript,
                    clinical->coding_change, clinical->protein_change.empty() ? mapping.protein_change : clinical->protein_change, {}});
            } else if (matches.empty()) {
                result.errors.push_back("Line " + std::to_string(line_number)
                    + ": clinical-only notation cannot be resolved in the BAM VAF workflow; include the genomic coordinate and REF>ALT allele");
            } else {
                result.errors.push_back("Line " + std::to_string(line_number)
                    + ": clinical notation maps to multiple loci/transcripts; include a transcript accession or genomic allele");
            }
            continue;
        }
        if (columns.size() == 4 || columns.size() >= 5) {
            const bool vcf_like = columns.size() >= 5;
            const auto& contig = columns[0];
            const auto& position_text = columns[1];
            const auto& reference_text = columns[vcf_like ? 3 : 2];
            const auto& alternate_text = columns[vcf_like ? 4 : 3];
            std::int64_t one_based_position{};
            const auto reference = uppercase(reference_text);
            const auto alternate = uppercase(alternate_text);
            if (!parse_positive(position_text, one_based_position) || !safe_position(one_based_position) || !supported_alleles(reference, alternate)) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": invalid variant (expected a position and different A/C/G/T/N REF and ALT alleles)");
            } else {
                result.queries.emplace_back(VariantQuery{line, contig, one_based_position - 1, reference, alternate, {}, {}, {}, {}, {}});
            }
            continue;
        }
        const auto colon = line.find(':');
        if (colon == std::string::npos || colon == 0) {
            result.errors.push_back("Line " + std::to_string(line_number) + ": expected contig:position or contig:start-end");
            continue;
        }
        const auto contig = line.substr(0, colon);
        const auto payload = trim(line.substr(colon + 1));
        const auto arrow = payload.find('>');
        if (arrow != std::string::npos) {
            const auto space = payload.find_first_of(" \t");
            const auto allele_start = space == std::string::npos ? 0 : space + 1;
            const auto position_text = trim(payload.substr(0, allele_start));
            const auto allele_text = trim(payload.substr(allele_start));
            const auto allele_arrow = allele_text.find('>');
            std::int64_t one_based_position{};
            if (allele_arrow == std::string::npos || !parse_positive(position_text, one_based_position) || !safe_position(one_based_position)) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": expected chr:position REF>ALT");
                continue;
            }
            const auto reference = uppercase(trim(allele_text.substr(0, allele_arrow)));
            const auto alternate = uppercase(trim(allele_text.substr(allele_arrow + 1)));
            if (!supported_alleles(reference, alternate)) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": invalid variant (expected a position and different A/C/G/T/N REF and ALT alleles)");
                continue;
            }
            result.queries.emplace_back(VariantQuery{line, contig, one_based_position - 1, reference, alternate, {}, {}, {}, {}, {}});
            continue;
        }
        const auto dash = payload.find('-');
        if (dash != std::string::npos) {
            std::int64_t start{};
            std::int64_t end{};
            if (!parse_positive(trim(payload.substr(0, dash)), start) || !parse_positive(trim(payload.substr(dash + 1)), end) || end < start) {
                result.errors.push_back("Line " + std::to_string(line_number) + ": invalid one-based region");
                continue;
            }
            result.queries.emplace_back(RegionQuery{line, {contig, start - 1, end}});
            continue;
        }
        result.errors.push_back("Line " + std::to_string(line_number) + ": expected chr:position REF>ALT or chr:start-end");
    }
    return result;
}

LoadedClinicalMappings load_clinical_mappings(const std::string& local_path) {
    LoadedClinicalMappings loaded;
    if (local_path.empty()) return loaded;
    if (local_path.find("://") != std::string::npos) {
        loaded.errors.push_back("Clinical mapping tables must be local files.");
        return loaded;
    }
    std::ifstream input(local_path);
    if (!input) {
        loaded.errors.push_back("Could not open clinical mapping TSV: " + local_path);
        return loaded;
    }
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        const auto cleaned = trim(line);
        if (cleaned.empty() || cleaned.starts_with('#')) continue;
        const auto fields = split_tabs(cleaned);
        if (fields.size() >= 2 && uppercase(fields[0]) == "GENE" && uppercase(fields[1]) == "TRANSCRIPT") continue;
        if (fields.size() != 8) {
            loaded.errors.push_back("Clinical mapping TSV line " + std::to_string(line_number) + ": expected 8 tab-separated columns");
            continue;
        }
        std::int64_t one_based_position{};
        const auto reference = uppercase(fields[6]);
        const auto alternate = uppercase(fields[7]);
        if (fields[0].empty() || fields[2].empty() || fields[4].empty()
            || !parse_positive(fields[5], one_based_position) || !safe_position(one_based_position)
            || !supported_alleles(reference, alternate)) {
            loaded.errors.push_back("Clinical mapping TSV line " + std::to_string(line_number) + ": invalid mapping values");
            continue;
        }
        if (loaded.mappings.size() == 100000) {
            loaded.errors.push_back("Clinical mapping TSV is limited to 100,000 entries");
            break;
        }
        loaded.mappings.push_back({fields[0], fields[1], fields[2], fields[3], fields[4], one_based_position - 1, reference, alternate});
    }
    return loaded;
}

}  // namespace bamseek
