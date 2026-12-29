#pragma once

#include <algorithm>
#include <charconv>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/hts.h>
#include <htslib/kseq.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include "igv/error.hpp"
#include "igv/interval.hpp"
#include "igv/records.hpp"
#include "igv/resource.hpp"

namespace igv::detail {

struct HtsFileDeleter {
    void operator()(htsFile* file) const noexcept {
        if (file != nullptr) hts_close(file);
    }
};
using HtsFilePtr = std::unique_ptr<htsFile, HtsFileDeleter>;

struct TbxDeleter {
    void operator()(tbx_t* index) const noexcept {
        if (index != nullptr) tbx_destroy(index);
    }
};
using TbxPtr = std::unique_ptr<tbx_t, TbxDeleter>;

struct HtsIteratorDeleter {
    void operator()(hts_itr_t* iterator) const noexcept {
        if (iterator != nullptr) hts_itr_destroy(iterator);
    }
};
using HtsIteratorPtr = std::unique_ptr<hts_itr_t, HtsIteratorDeleter>;

class KString {
public:
    KString() = default;
    ~KString() { std::free(value_.s); }
    KString(const KString&) = delete;
    KString& operator=(const KString&) = delete;

    [[nodiscard]] kstring_t* get() noexcept { return &value_; }
    [[nodiscard]] std::string_view view() const noexcept {
        return value_.s == nullptr ? std::string_view{} : std::string_view(value_.s, value_.l);
    }

private:
    kstring_t value_{0, 0, nullptr};
};

[[nodiscard]] inline bool next_text_line(htsFile* file, KString& line) {
    const int status = hts_getline(file, KS_SEP_LINE, line.get());
    if (status < -1) throw Error(ErrorCode::io_error, "failed reading text resource");
    return status >= 0;
}

[[nodiscard]] inline bool record_read_succeeded(int status) {
    if (status < -1) throw Error(ErrorCode::malformed_data, "failed reading alignment or variant record");
    return status >= 0;
}

[[nodiscard]] inline HtsFilePtr open_hts(const Resource& resource, const char* mode = "r") {
    if (!resource.http_headers.empty()) {
        throw Error(ErrorCode::unsupported_format,
                    "custom HTTP headers are not supported by the current public-HTTP transport");
    }
    HtsFilePtr file(hts_open(resource.uri.c_str(), mode));
    if (!file) {
        throw Error(ErrorCode::io_error, "could not open resource: " + resource.uri);
    }
    return file;
}

[[nodiscard]] inline std::vector<std::string_view> split(std::string_view value, char delimiter) {
    std::vector<std::string_view> fields;
    std::size_t begin = 0;
    while (begin <= value.size()) {
        const auto end = value.find(delimiter, begin);
        if (end == std::string_view::npos) {
            fields.emplace_back(value.substr(begin));
            break;
        }
        fields.emplace_back(value.substr(begin, end - begin));
        begin = end + 1;
    }
    return fields;
}

// BED-family files are formally tab-delimited, but many tools emit simple
// whitespace-delimited BED/bedGraph/BEDPE files. Preserve tabs when present so
// names may contain spaces, and otherwise accept runs of ASCII whitespace.
[[nodiscard]] inline std::vector<std::string_view> split_columns(std::string_view value) {
    if (value.find('\t') != std::string_view::npos) return split(value, '\t');
    std::vector<std::string_view> fields;
    std::size_t begin = 0;
    while (begin < value.size()) {
        while (begin < value.size() && std::isspace(static_cast<unsigned char>(value[begin])) != 0) ++begin;
        if (begin == value.size()) break;
        std::size_t end = begin;
        while (end < value.size() && std::isspace(static_cast<unsigned char>(value[end])) == 0) ++end;
        fields.emplace_back(value.substr(begin, end - begin));
        begin = end;
    }
    return fields;
}

[[nodiscard]] inline std::string trim(std::string_view value) {
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.front())) != 0) {
        value.remove_prefix(1);
    }
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.back())) != 0) {
        value.remove_suffix(1);
    }
    return std::string(value);
}

template <typename Integer>
[[nodiscard]] Integer parse_integer(std::string_view value, std::string_view field_name) {
    Integer parsed{};
    const auto* begin = value.data();
    const auto* end = begin + value.size();
    const auto result = std::from_chars(begin, end, parsed);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw Error(ErrorCode::malformed_data,
                    "invalid integer in " + std::string(field_name) + ": " + std::string(value));
    }
    return parsed;
}

[[nodiscard]] inline double parse_double(std::string_view value, std::string_view field_name) {
    std::string copy(value);
    char* end = nullptr;
    errno = 0;
    const double parsed = std::strtod(copy.c_str(), &end);
    if (errno != 0 || end == copy.c_str() || end != copy.c_str() + copy.size()) {
        throw Error(ErrorCode::malformed_data,
                    "invalid number in " + std::string(field_name) + ": " + copy);
    }
    return parsed;
}

[[nodiscard]] inline TbxPtr load_tabix(const Resource& resource) {
    tbx_t* raw = tbx_index_load3(
        resource.uri.c_str(), resource.index_uri ? resource.index_uri->c_str() : nullptr,
        HTS_IDX_SILENT_FAIL);
    return TbxPtr(raw);
}

template <typename Parse, typename Result>
[[nodiscard]] std::vector<Result> query_text_records(
    const Resource& resource,
    const GenomicInterval& interval,
    Parse&& parse_record) {
    interval.validate();
    std::vector<Result> results;
    auto file = open_hts(resource);
    auto tabix = load_tabix(resource);
    KString line;

    if (tabix) {
        const int tid = tbx_name2id(tabix.get(), interval.contig.c_str());
        if (tid < 0) return results;
        HtsIteratorPtr iterator(tbx_itr_queryi(tabix.get(), tid, interval.start, interval.end));
        if (!iterator) return results;
        int status;
        while ((status = tbx_itr_next(file.get(), tabix.get(), iterator.get(), line.get())) >= 0) {
            auto parsed = parse_record(line.view());
            if (parsed && parsed->interval.overlaps(interval)) results.emplace_back(std::move(*parsed));
        }
        if (status < -1) throw Error(ErrorCode::io_error, "failed reading indexed text resource");
        return results;
    }

    while (next_text_line(file.get(), line)) {
        auto parsed = parse_record(line.view());
        if (parsed && parsed->interval.overlaps(interval)) results.emplace_back(std::move(*parsed));
    }
    return results;
}

template <typename Parse, typename Result>
[[nodiscard]] RecordBatch<Result> read_text_records(
    const Resource& resource,
    std::size_t max_records,
    Parse&& parse_record) {
    RecordBatch<Result> batch;
    batch.records.reserve(std::min<std::size_t>(max_records, 4096));
    auto file = open_hts(resource);
    KString line;
    while (next_text_line(file.get(), line)) {
        std::optional<Result> parsed;
        try {
            parsed = parse_record(line.view());
        } catch (const Error& error) {
            if (error.code() != ErrorCode::malformed_data) throw;
            ++batch.skipped_records;
            continue;
        }
        if (!parsed) continue;
        if (batch.records.size() >= max_records) {
            batch.truncated = true;
            break;
        }
        batch.records.emplace_back(std::move(*parsed));
    }
    return batch;
}

[[nodiscard]] inline std::string lower(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

}  // namespace igv::detail
