#include "igv/readers.hpp"

#include <algorithm>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "internal.hpp"

namespace igv {
namespace {

std::vector<std::string> read_header_lines(const Resource& resource) {
    auto file = detail::open_hts(resource);
    detail::KString line;
    std::vector<std::string> headers;
    while (detail::next_text_line(file.get(), line)) {
        const auto value = line.view();
        if (value.empty()) continue;
        if (value.front() == '#' || value.starts_with("track") || value.starts_with("browser")) {
            headers.emplace_back(value);
        } else {
            break;
        }
    }
    return headers;
}

std::optional<double> optional_score(std::string_view value) {
    if (value.empty() || value == ".") return std::nullopt;
    return detail::parse_double(value, "score");
}

std::optional<Feature> parse_bed_record(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser")) {
        return std::nullopt;
    }
    const auto fields = detail::split_columns(line);
    if (fields.size() < 3) {
        throw Error(ErrorCode::malformed_data, "BED record requires at least three tab-separated columns");
    }
    Feature feature;
    feature.interval = {
        std::string(fields[0]),
        detail::parse_integer<std::int64_t>(fields[1], "chromStart"),
        detail::parse_integer<std::int64_t>(fields[2], "chromEnd")};
    feature.interval.validate();
    feature.type = "BED";
    if (fields.size() > 3 && fields[3] != ".") feature.name = std::string(fields[3]);
    if (fields.size() > 4) feature.score = optional_score(fields[4]);
    if (fields.size() > 5) feature.strand = parse_strand(fields[5]);
    if (fields.size() > 6) feature.thick_start = detail::parse_integer<std::int64_t>(fields[6], "thickStart");
    if (fields.size() > 7) feature.thick_end = detail::parse_integer<std::int64_t>(fields[7], "thickEnd");
    if (fields.size() > 8) feature.color = std::string(fields[8]);

    if (fields.size() >= 12) {
        const auto block_count = detail::parse_integer<std::size_t>(fields[9], "blockCount");
        const auto sizes = detail::split(fields[10], ',');
        const auto starts = detail::split(fields[11], ',');
        if (sizes.size() < block_count || starts.size() < block_count) {
            throw Error(ErrorCode::malformed_data, "BED blockCount exceeds blockSizes or blockStarts");
        }
        feature.blocks.reserve(block_count);
        for (std::size_t i = 0; i < block_count; ++i) {
            const auto start = feature.interval.start + detail::parse_integer<std::int64_t>(starts[i], "blockStart");
            const auto size = detail::parse_integer<std::int64_t>(sizes[i], "blockSize");
            feature.blocks.push_back({feature.interval.contig, start, start + size});
        }
    }

    static constexpr std::string_view extended_names[] = {
        "signalValue", "pValue", "qValue", "peak", "extra"};
    for (std::size_t i = 12; i < fields.size(); ++i) {
        const auto index = i - 12;
        const std::string key = index < std::size(extended_names)
                                    ? std::string(extended_names[index])
                                    : "column" + std::to_string(i + 1);
        feature.attributes.emplace(key, fields[i]);
    }
    feature.raw_record = std::string(line);
    return feature;
}

std::optional<Feature> parse_cytoband_record(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser")) {
        return std::nullopt;
    }
    const auto fields = detail::split_columns(line);
    if (fields.size() < 3) {
        throw Error(ErrorCode::malformed_data, "cytoband record requires at least three columns");
    }
    Feature feature;
    feature.interval = {
        std::string(fields[0]),
        detail::parse_integer<std::int64_t>(fields[1], "chromStart"),
        detail::parse_integer<std::int64_t>(fields[2], "chromEnd")};
    feature.interval.validate();
    feature.type = "cytoband";
    if (fields.size() > 3 && fields[3] != ".") feature.name = std::string(fields[3]);
    if (fields.size() > 4 && fields[4] != ".") feature.attributes.emplace("stain", fields[4]);
    for (std::size_t i = 5; i < fields.size(); ++i) {
        feature.attributes.emplace("column" + std::to_string(i + 1), fields[i]);
    }
    feature.raw_record = std::string(line);
    return feature;
}

Attributes parse_gff_attributes(std::string_view value) {
    Attributes result;
    for (auto field : detail::split(value, ';')) {
        while (!field.empty() && field.front() == ' ') field.remove_prefix(1);
        if (field.empty()) continue;
        auto separator = field.find('=');
        if (separator == std::string_view::npos) separator = field.find_first_of(" \t");
        if (separator == std::string_view::npos) {
            result.emplace(std::string(field), "true");
            continue;
        }
        auto key = field.substr(0, separator);
        auto value_field = field.substr(separator + 1);
        while (!value_field.empty() && std::isspace(static_cast<unsigned char>(value_field.front())) != 0) {
            value_field.remove_prefix(1);
        }
        if (value_field.size() >= 2 && value_field.front() == '"' && value_field.back() == '"') {
            value_field.remove_prefix(1);
            value_field.remove_suffix(1);
        }
        result.emplace(std::string(key), std::string(value_field));
    }
    return result;
}

std::optional<Feature> parse_gff_record(std::string_view line) {
    if (line.empty() || line.front() == '#') return std::nullopt;
    const auto fields = detail::split(line, '\t');
    if (fields.size() != 9) {
        throw Error(ErrorCode::malformed_data, "GFF/GTF record requires exactly nine tab-separated columns");
    }
    const auto one_based_start = detail::parse_integer<std::int64_t>(fields[3], "start");
    Feature feature;
    feature.interval = {
        std::string(fields[0]), one_based_start - 1,
        detail::parse_integer<std::int64_t>(fields[4], "end")};
    feature.interval.validate();
    if (fields[1] != ".") feature.source = std::string(fields[1]);
    feature.type = std::string(fields[2]);
    feature.score = optional_score(fields[5]);
    feature.strand = parse_strand(fields[6]);
    if (fields[7] != ".") feature.attributes.emplace("phase", fields[7]);
    auto attributes = parse_gff_attributes(fields[8]);
    feature.attributes.merge(attributes);
    for (const std::string_view candidate : {"Name", "gene_name", "transcript_name", "ID", "gene_id"}) {
        const auto it = feature.attributes.find(candidate);
        if (it != feature.attributes.end()) {
            feature.name = it->second;
            break;
        }
    }
    feature.raw_record = std::string(line);
    return feature;
}

std::optional<Feature> parse_peak_record(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser")) {
        return std::nullopt;
    }
    const auto fields = detail::split_columns(line);
    if (fields.size() >= 15) {
        auto feature = parse_bed_record(line);
        if (feature) feature->type = "gappedPeak";
        return feature;
    }
    if (fields.size() < 9) {
        throw Error(ErrorCode::malformed_data, "narrowPeak/broadPeak record requires at least nine columns");
    }
    Feature feature;
    feature.interval = {
        std::string(fields[0]),
        detail::parse_integer<std::int64_t>(fields[1], "chromStart"),
        detail::parse_integer<std::int64_t>(fields[2], "chromEnd")};
    feature.interval.validate();
    feature.type = fields.size() > 9 ? "narrowPeak" : "broadPeak";
    if (fields[3] != ".") feature.name = std::string(fields[3]);
    feature.score = optional_score(fields[4]);
    feature.strand = parse_strand(fields[5]);
    feature.attributes.emplace("signalValue", fields[6]);
    feature.attributes.emplace("pValue", fields[7]);
    feature.attributes.emplace("qValue", fields[8]);
    if (fields.size() > 9) feature.attributes.emplace("peak", fields[9]);
    feature.raw_record = std::string(line);
    return feature;
}

bool looks_like_strand(std::string_view value) {
    return value == "+" || value == "-" || value == ".";
}

std::optional<Feature> parse_genepred_record(std::string_view line) {
    if (line.empty() || line.front() == '#') return std::nullopt;
    const auto fields = detail::split(line, '\t');
    std::size_t offset = 0;
    if (fields.size() >= 11 && looks_like_strand(fields[3])) offset = 1;
    else if (fields.size() < 10 || !looks_like_strand(fields[2])) {
        throw Error(ErrorCode::malformed_data, "genePred/refFlat record has an invalid column layout");
    }

    Feature feature;
    feature.name = std::string(fields[offset]);
    feature.interval = {
        std::string(fields[offset + 1]),
        detail::parse_integer<std::int64_t>(fields[offset + 3], "txStart"),
        detail::parse_integer<std::int64_t>(fields[offset + 4], "txEnd")};
    feature.interval.validate();
    feature.strand = parse_strand(fields[offset + 2]);
    feature.type = "transcript";
    feature.thick_start = detail::parse_integer<std::int64_t>(fields[offset + 5], "cdsStart");
    feature.thick_end = detail::parse_integer<std::int64_t>(fields[offset + 6], "cdsEnd");
    const auto exon_count = detail::parse_integer<std::size_t>(fields[offset + 7], "exonCount");
    const auto starts = detail::split(fields[offset + 8], ',');
    const auto ends = detail::split(fields[offset + 9], ',');
    if (starts.size() < exon_count || ends.size() < exon_count) {
        throw Error(ErrorCode::malformed_data, "genePred exonCount exceeds exon arrays");
    }
    feature.blocks.reserve(exon_count);
    for (std::size_t i = 0; i < exon_count; ++i) {
        feature.blocks.push_back({
            feature.interval.contig,
            detail::parse_integer<std::int64_t>(starts[i], "exonStart"),
            detail::parse_integer<std::int64_t>(ends[i], "exonEnd")});
    }
    if (offset == 1) feature.attributes.emplace("leadingField", fields[0]);
    for (std::size_t i = offset + 10; i < fields.size(); ++i) {
        feature.attributes.emplace("column" + std::to_string(i + 1), fields[i]);
    }
    feature.raw_record = std::string(line);
    return feature;
}

std::optional<Feature> parse_psl_record(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("psLayout") ||
        line.starts_with("match") || line.front() == '-') return std::nullopt;
    const auto fields = detail::split(line, '\t');
    if (fields.size() < 21) throw Error(ErrorCode::malformed_data, "PSL record requires at least 21 columns");
    Feature feature;
    feature.interval = {
        std::string(fields[13]),
        detail::parse_integer<std::int64_t>(fields[15], "tStart"),
        detail::parse_integer<std::int64_t>(fields[16], "tEnd")};
    feature.interval.validate();
    feature.name = std::string(fields[9]);
    feature.type = "PSL";
    feature.strand = parse_strand(fields[8].substr(0, 1));
    feature.score = static_cast<double>(detail::parse_integer<std::int64_t>(fields[0], "matches"));
    feature.attributes.emplace("querySize", fields[10]);
    feature.attributes.emplace("queryStart", fields[11]);
    feature.attributes.emplace("queryEnd", fields[12]);
    feature.attributes.emplace("mismatches", fields[1]);
    const auto count = detail::parse_integer<std::size_t>(fields[17], "blockCount");
    const auto sizes = detail::split(fields[18], ',');
    const auto starts = detail::split(fields[20], ',');
    if (sizes.size() < count || starts.size() < count) {
        throw Error(ErrorCode::malformed_data, "PSL blockCount exceeds target block arrays");
    }
    for (std::size_t i = 0; i < count; ++i) {
        const auto start = detail::parse_integer<std::int64_t>(starts[i], "tStart block");
        const auto size = detail::parse_integer<std::int64_t>(sizes[i], "blockSize");
        feature.blocks.push_back({feature.interval.contig, start, start + size});
    }
    feature.raw_record = std::string(line);
    return feature;
}

std::optional<Feature> parse_paf_record(std::string_view line) {
    if (line.empty() || line.front() == '#') return std::nullopt;
    const auto fields = detail::split(line, '\t');
    if (fields.size() < 12) throw Error(ErrorCode::malformed_data, "PAF record requires at least 12 columns");
    Feature feature;
    feature.interval = {
        std::string(fields[5]),
        detail::parse_integer<std::int64_t>(fields[7], "targetStart"),
        detail::parse_integer<std::int64_t>(fields[8], "targetEnd")};
    feature.interval.validate();
    feature.name = std::string(fields[0]);
    feature.type = "PAF";
    feature.strand = parse_strand(fields[4]);
    feature.score = static_cast<double>(detail::parse_integer<std::int64_t>(fields[11], "mappingQuality"));
    feature.attributes.emplace("queryLength", fields[1]);
    feature.attributes.emplace("queryStart", fields[2]);
    feature.attributes.emplace("queryEnd", fields[3]);
    feature.attributes.emplace("residueMatches", fields[9]);
    feature.attributes.emplace("alignmentBlockLength", fields[10]);
    for (std::size_t i = 12; i < fields.size(); ++i) {
        const auto first = fields[i].find(':');
        const auto second = first == std::string_view::npos ? first : fields[i].find(':', first + 1);
        if (first != std::string_view::npos && second != std::string_view::npos) {
            feature.attributes.emplace(std::string(fields[i].substr(0, first)),
                                       std::string(fields[i].substr(second + 1)));
        }
    }
    feature.raw_record = std::string(line);
    return feature;
}

class TextFeatureReader final : public FeatureReader {
public:
    using Parser = std::optional<Feature> (*)(std::string_view);

    TextFeatureReader(Resource resource, Parser parser)
        : resource_(std::move(resource)), parser_(parser), headers_(read_header_lines(resource_)) {}

    [[nodiscard]] const std::vector<std::string>& header_lines() const noexcept override { return headers_; }

    [[nodiscard]] std::vector<Feature> get(const GenomicInterval& interval) const override {
        return detail::query_text_records<Parser, Feature>(resource_, interval, Parser{parser_});
    }

    [[nodiscard]] RecordBatch<Feature> read_all(std::size_t max_records) const override {
        return detail::read_text_records<Parser, Feature>(resource_, max_records, Parser{parser_});
    }

private:
    Resource resource_;
    Parser parser_;
    std::vector<std::string> headers_;
};

}  // namespace

std::unique_ptr<FeatureReader> open_bed(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_bed_record);
}

std::unique_ptr<FeatureReader> open_cytoband(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_cytoband_record);
}

std::unique_ptr<FeatureReader> open_gff(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_gff_record);
}

std::unique_ptr<FeatureReader> open_peak(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_peak_record);
}

std::unique_ptr<FeatureReader> open_genepred(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_genepred_record);
}

std::unique_ptr<FeatureReader> open_psl(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_psl_record);
}

std::unique_ptr<FeatureReader> open_paf(const Resource& resource) {
    return std::make_unique<TextFeatureReader>(resource, &parse_paf_record);
}

}  // namespace igv
