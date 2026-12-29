#include "igv/readers.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "internal.hpp"

namespace igv {
namespace {

std::optional<SignalValue> parse_bedgraph_record(std::string_view line) {
    if (line.empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser")) {
        return std::nullopt;
    }
    const auto fields = detail::split_columns(line);
    if (fields.size() < 4) {
        throw Error(ErrorCode::malformed_data, "bedGraph record requires four tab-separated columns");
    }
    SignalValue signal{{
        std::string(fields[0]),
        detail::parse_integer<std::int64_t>(fields[1], "chromStart"),
        detail::parse_integer<std::int64_t>(fields[2], "chromEnd")},
        detail::parse_double(fields[3], "value")};
    signal.interval.validate();
    return signal;
}

class BedGraphReader final : public SignalReader {
public:
    explicit BedGraphReader(Resource resource) : resource_(std::move(resource)) {}

    [[nodiscard]] std::vector<SignalValue> get(const GenomicInterval& interval) const override {
        return detail::query_text_records<decltype(&parse_bedgraph_record), SignalValue>(
            resource_, interval, &parse_bedgraph_record);
    }

    [[nodiscard]] RecordBatch<SignalValue> read_all(std::size_t max_records) const override {
        return detail::read_text_records<decltype(&parse_bedgraph_record), SignalValue>(
            resource_, max_records, &parse_bedgraph_record);
    }

private:
    Resource resource_;
};

std::optional<std::string> directive_value(std::string_view line, std::string_view key) {
    const std::string token = std::string(key) + "=";
    const auto position = line.find(token);
    if (position == std::string_view::npos) return std::nullopt;
    auto value = line.substr(position + token.size());
    if (const auto end = value.find_first_of(" \t"); end != std::string_view::npos) value = value.substr(0, end);
    return std::string(value);
}

std::int64_t positive_wig_integer(std::string_view value, std::string_view field) {
    const auto parsed = detail::parse_integer<std::int64_t>(value, field);
    if (parsed <= 0) throw Error(ErrorCode::malformed_data, "WIG " + std::string(field) + " must be positive");
    return parsed;
}

std::int64_t wig_sum(std::int64_t start, std::int64_t delta) {
    if (delta > std::numeric_limits<std::int64_t>::max() - start) {
        throw Error(ErrorCode::malformed_data, "WIG coordinate overflow");
    }
    return start + delta;
}

class WigReader final : public SignalReader {
public:
    explicit WigReader(Resource resource) : resource_(std::move(resource)) {}

    [[nodiscard]] std::vector<SignalValue> get(const GenomicInterval& interval) const override {
        return read(&interval, std::numeric_limits<std::size_t>::max()).records;
    }

    [[nodiscard]] RecordBatch<SignalValue> read_all(std::size_t max_records) const override {
        return read(nullptr, max_records);
    }

private:
    [[nodiscard]] RecordBatch<SignalValue> read(
        const GenomicInterval* interval, std::size_t max_records) const {
        if (interval != nullptr) interval->validate();
        auto file = detail::open_hts(resource_);
        detail::KString line;
        RecordBatch<SignalValue> batch;
        batch.records.reserve(std::min<std::size_t>(max_records, 4096));
        enum class Mode { bedgraph, variable, fixed } mode = Mode::bedgraph;
        std::string contig;
        std::int64_t span = 1;
        std::int64_t step = 1;
        std::int64_t next_start = 0;

        while (detail::next_text_line(file.get(), line)) {
            const auto value = line.view();
            if (value.empty() || value.front() == '#' || value.starts_with("track") || value.starts_with("browser")) {
                continue;
            }
            if (value.starts_with("variableStep")) {
                mode = Mode::variable;
                const auto chrom = directive_value(value, "chrom");
                if (!chrom) throw Error(ErrorCode::malformed_data, "variableStep is missing chrom");
                contig = *chrom;
                span = directive_value(value, "span")
                           ? positive_wig_integer(*directive_value(value, "span"), "span")
                           : 1;
                continue;
            }
            if (value.starts_with("fixedStep")) {
                mode = Mode::fixed;
                const auto chrom = directive_value(value, "chrom");
                const auto start = directive_value(value, "start");
                if (!chrom || !start) throw Error(ErrorCode::malformed_data, "fixedStep is missing chrom or start");
                contig = *chrom;
                next_start = positive_wig_integer(*start, "start") - 1;
                step = directive_value(value, "step")
                           ? positive_wig_integer(*directive_value(value, "step"), "step")
                           : 1;
                span = directive_value(value, "span")
                           ? positive_wig_integer(*directive_value(value, "span"), "span")
                           : 1;
                continue;
            }

            SignalValue signal;
            if (mode == Mode::bedgraph) {
                const auto parsed = parse_bedgraph_record(value);
                if (!parsed) continue;
                signal = *parsed;
            } else if (mode == Mode::variable) {
                const auto fields = detail::split_columns(value);
                if (fields.size() < 2) throw Error(ErrorCode::malformed_data, "variableStep record requires position and value");
                const auto start = positive_wig_integer(fields[0], "position") - 1;
                signal = {{contig, start, wig_sum(start, span)}, detail::parse_double(fields[1], "value")};
            } else {
                signal = {{contig, next_start, wig_sum(next_start, span)}, detail::parse_double(value, "value")};
                next_start = wig_sum(next_start, step);
            }
            if (interval != nullptr && !signal.interval.overlaps(*interval)) continue;
            if (batch.records.size() >= max_records) {
                batch.truncated = true;
                break;
            }
            batch.records.push_back(std::move(signal));
        }
        return batch;
    }

    Resource resource_;
};

}  // namespace

std::unique_ptr<SignalReader> open_bedgraph(const Resource& resource) {
    return std::make_unique<BedGraphReader>(resource);
}

std::unique_ptr<SignalReader> open_wig(const Resource& resource) {
    return std::make_unique<WigReader>(resource);
}

}  // namespace igv
