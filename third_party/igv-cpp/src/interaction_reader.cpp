#include "igv/readers.hpp"

#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "internal.hpp"

namespace igv {
namespace {

using Parser = std::optional<Interaction> (*)(std::string_view);

std::optional<double> score(std::string_view value) {
    return value.empty() || value == "." ? std::nullopt
                                           : std::optional(detail::parse_double(value, "interaction score"));
}

std::optional<Interaction> parse_bedpe(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser")) {
        return std::nullopt;
    }
    const auto fields = detail::split_columns(line);
    if (fields.size() < 6) throw Error(ErrorCode::malformed_data, "BEDPE record requires at least six columns");
    Interaction interaction;
    interaction.first = {
        std::string(fields[0]), detail::parse_integer<std::int64_t>(fields[1], "start1"),
        detail::parse_integer<std::int64_t>(fields[2], "end1")};
    interaction.second = {
        std::string(fields[3]), detail::parse_integer<std::int64_t>(fields[4], "start2"),
        detail::parse_integer<std::int64_t>(fields[5], "end2")};
    interaction.first.validate();
    interaction.second.validate();
    if (fields.size() > 6 && fields[6] != ".") interaction.name = std::string(fields[6]);
    if (fields.size() > 7) interaction.score = score(fields[7]);
    if (fields.size() > 8) {
        if (fields[8].starts_with("#") || fields[8].find(',') != std::string_view::npos) {
            // Juicebox-style BEDPE files commonly place an RGB color in column 9
            // instead of the standard first-anchor strand.
            interaction.attributes.emplace("color", fields[8]);
        } else {
            interaction.first_strand = parse_strand(fields[8]);
        }
    }
    if (fields.size() > 9) interaction.second_strand = parse_strand(fields[9]);
    for (std::size_t i = 10; i < fields.size(); ++i) {
        interaction.attributes.emplace("column" + std::to_string(i + 1), fields[i]);
    }
    interaction.raw_record = std::string(line);
    return interaction;
}

std::optional<Interaction> parse_interact(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser")) {
        return std::nullopt;
    }
    const auto fields = detail::split_columns(line);
    if (fields.size() < 18) throw Error(ErrorCode::malformed_data, "UCSC interact record requires 18 columns");
    Interaction interaction;
    interaction.first = {
        std::string(fields[8]), detail::parse_integer<std::int64_t>(fields[9], "sourceStart"),
        detail::parse_integer<std::int64_t>(fields[10], "sourceEnd")};
    interaction.second = {
        std::string(fields[13]), detail::parse_integer<std::int64_t>(fields[14], "targetStart"),
        detail::parse_integer<std::int64_t>(fields[15], "targetEnd")};
    interaction.first.validate();
    interaction.second.validate();
    interaction.name = fields[3] == "." ? std::string{} : std::string(fields[3]);
    interaction.score = score(fields[4]);
    interaction.first_strand = parse_strand(fields[12]);
    interaction.second_strand = parse_strand(fields[17]);
    interaction.attributes.emplace("value", fields[5]);
    interaction.attributes.emplace("experiment", fields[6]);
    interaction.attributes.emplace("color", fields[7]);
    interaction.attributes.emplace("sourceName", fields[11]);
    interaction.attributes.emplace("targetName", fields[16]);
    interaction.raw_record = std::string(line);
    return interaction;
}

class TextInteractionReader final : public InteractionReader {
public:
    TextInteractionReader(Resource resource, Parser parser)
        : resource_(std::move(resource)), parser_(parser) {}

    std::vector<Interaction> get(const GenomicInterval& interval) const override {
        interval.validate();
        auto file = detail::open_hts(resource_);
        detail::KString line;
        std::vector<Interaction> result;
        while (detail::next_text_line(file.get(), line)) {
            auto interaction = parser_(line.view());
            if (interaction && (interaction->first.overlaps(interval) || interaction->second.overlaps(interval))) {
                result.push_back(std::move(*interaction));
            }
        }
        return result;
    }

    RecordBatch<Interaction> read_all(std::size_t max_records) const override {
        return detail::read_text_records<Parser, Interaction>(resource_, max_records, Parser{parser_});
    }

private:
    Resource resource_;
    Parser parser_;
};

}  // namespace


std::unique_ptr<InteractionReader> open_bedpe(const Resource& resource) {
    return std::make_unique<TextInteractionReader>(resource, &parse_bedpe);
}

std::unique_ptr<InteractionReader> open_interact(const Resource& resource) {
    return std::make_unique<TextInteractionReader>(resource, &parse_interact);
}

}  // namespace igv
