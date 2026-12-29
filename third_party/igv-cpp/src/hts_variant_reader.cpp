#include "igv/readers.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/vcf.h>

#include "igv/format.hpp"
#include "internal.hpp"

namespace igv {
namespace {

struct BcfHeaderDeleter {
    void operator()(bcf_hdr_t* header) const noexcept {
        if (header != nullptr) bcf_hdr_destroy(header);
    }
};

struct BcfRecordDeleter {
    void operator()(bcf1_t* record) const noexcept {
        if (record != nullptr) bcf_destroy(record);
    }
};

struct HtsIndexDeleter {
    void operator()(hts_idx_t* index) const noexcept {
        if (index != nullptr) hts_idx_destroy(index);
    }
};

Attributes parse_info(std::string_view field) {
    Attributes result;
    if (field == "." || field.empty()) return result;
    for (const auto item : detail::split(field, ';')) {
        const auto separator = item.find('=');
        if (separator == std::string_view::npos) result.emplace(std::string(item), "true");
        else result.emplace(std::string(item.substr(0, separator)), std::string(item.substr(separator + 1)));
    }
    return result;
}

Variant parse_vcf_record(std::string_view line, const std::vector<std::string>& samples) {
    const auto fields = detail::split(line, '\t');
    if (fields.size() < 8) {
        throw Error(ErrorCode::malformed_data, "VCF record requires at least eight tab-separated columns");
    }
    const auto start = detail::parse_integer<std::int64_t>(fields[1], "POS") - 1;
    Variant variant;
    variant.reference = std::string(fields[3]);
    variant.info = parse_info(fields[7]);
    std::int64_t end = start + std::max<std::int64_t>(1, static_cast<std::int64_t>(variant.reference.size()));
    if (const auto it = variant.info.find("END"); it != variant.info.end()) {
        end = detail::parse_integer<std::int64_t>(it->second, "INFO/END");
    }
    variant.interval = {std::string(fields[0]), start, end};
    variant.interval.validate();
    if (fields[2] != ".") variant.id = std::string(fields[2]);
    if (fields[4] != ".") {
        for (const auto allele : detail::split(fields[4], ',')) variant.alternate_alleles.emplace_back(allele);
    }
    if (fields[5] != ".") variant.quality = detail::parse_double(fields[5], "QUAL");
    if (fields[6] != ".") {
        for (const auto filter : detail::split(fields[6], ';')) variant.filters.emplace_back(filter);
    }
    if (fields.size() > 8) {
        const auto keys = detail::split(fields[8], ':');
        const auto count = std::min(samples.size(), fields.size() - 9);
        variant.calls.reserve(count);
        for (std::size_t sample_index = 0; sample_index < count; ++sample_index) {
            SampleCall call;
            call.sample = samples[sample_index];
            const auto values = detail::split(fields[9 + sample_index], ':');
            for (std::size_t i = 0; i < keys.size(); ++i) {
                call.fields.emplace(std::string(keys[i]), i < values.size() ? std::string(values[i]) : ".");
            }
            variant.calls.push_back(std::move(call));
        }
    }
    variant.raw_record = std::string(line);
    return variant;
}

std::optional<std::int64_t> contig_length(std::string_view header, std::string_view contig) {
    const std::string prefix = "##contig=<ID=" + std::string(contig);
    auto begin = header.find(prefix);
    while (begin != std::string_view::npos) {
        const auto after = begin + prefix.size();
        if (after < header.size() && (header[after] == ',' || header[after] == '>')) break;
        begin = header.find(prefix, after);
    }
    if (begin == std::string_view::npos) return std::nullopt;
    const auto line_end = header.find('\n', begin);
    const auto line = header.substr(begin, line_end - begin);
    const auto length_pos = line.find("length=");
    if (length_pos == std::string_view::npos) return std::nullopt;
    auto value = line.substr(length_pos + 7);
    const auto end = value.find_first_of(",>");
    value = value.substr(0, end);
    return detail::parse_integer<std::int64_t>(value, "contig length");
}

class HtsVariantReader final : public VariantReader {
public:
    explicit HtsVariantReader(Resource resource)
        : resource_(std::move(resource)), binary_(detect_format(resource_) == Format::bcf) {
        auto file = detail::open_hts(resource_);
        std::unique_ptr<bcf_hdr_t, BcfHeaderDeleter> header(bcf_hdr_read(file.get()));
        if (!header) throw Error(ErrorCode::malformed_data, "could not read variant header: " + resource_.uri);

        detail::KString text;
        if (bcf_hdr_format(header.get(), 0, text.get()) != 0) {
            throw Error(ErrorCode::malformed_data, "could not format variant header: " + resource_.uri);
        }
        header_text_ = std::string(text.view());
        for (int i = 0; i < bcf_hdr_nsamples(header.get()); ++i) samples_.emplace_back(header->samples[i]);

        int count = 0;
        const char** names = bcf_hdr_seqnames(header.get(), &count);
        if (names != nullptr) {
            for (int i = 0; i < count; ++i) {
                sequences_.push_back({names[i], contig_length(header_text_, names[i]).value_or(0)});
            }
            std::free(names);
        }

        if (binary_) {
            std::unique_ptr<hts_idx_t, HtsIndexDeleter> index(
                bcf_index_load3(resource_.uri.c_str(),
                                resource_.index_uri ? resource_.index_uri->c_str() : nullptr,
                                HTS_IDX_SILENT_FAIL));
            indexed_ = index != nullptr;
        } else {
            indexed_ = detail::load_tabix(resource_) != nullptr;
        }
    }

    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept override { return sequences_; }
    [[nodiscard]] const std::vector<std::string>& samples() const noexcept override { return samples_; }
    [[nodiscard]] const std::string& header_text() const noexcept override { return header_text_; }
    [[nodiscard]] bool indexed() const noexcept override { return indexed_; }

    [[nodiscard]] std::vector<Variant> get(const GenomicInterval& interval) const override {
        if (!binary_) {
            auto parser = [&](std::string_view line) -> std::optional<Variant> {
                if (line.empty() || line.front() == '#') return std::nullopt;
                return parse_vcf_record(line, samples_);
            };
            return detail::query_text_records<decltype(parser), Variant>(resource_, interval, std::move(parser));
        }
        return query_bcf(interval);
    }

private:
    std::vector<Variant> query_bcf(const GenomicInterval& interval) const {
        interval.validate();
        auto file = detail::open_hts(resource_);
        std::unique_ptr<bcf_hdr_t, BcfHeaderDeleter> header(bcf_hdr_read(file.get()));
        if (!header) throw Error(ErrorCode::malformed_data, "could not read BCF header: " + resource_.uri);
        std::unique_ptr<hts_idx_t, HtsIndexDeleter> index(
            bcf_index_load3(resource_.uri.c_str(),
                            resource_.index_uri ? resource_.index_uri->c_str() : nullptr,
                            HTS_IDX_SILENT_FAIL));
        std::unique_ptr<bcf1_t, BcfRecordDeleter> record(bcf_init());
        std::vector<Variant> results;

        auto append_record = [&] {
            detail::KString formatted;
            if (vcf_format1(header.get(), record.get(), formatted.get()) < 0) {
                throw Error(ErrorCode::malformed_data, "could not format BCF record");
            }
            auto variant = parse_vcf_record(formatted.view(), samples_);
            if (variant.interval.overlaps(interval)) results.push_back(std::move(variant));
        };

        if (index) {
            const int tid = bcf_hdr_name2id(header.get(), interval.contig.c_str());
            if (tid < 0) return results;
            detail::HtsIteratorPtr iterator(bcf_itr_queryi(index.get(), tid, interval.start, interval.end));
            if (!iterator) return results;
            while (detail::record_read_succeeded(bcf_itr_next(file.get(), iterator.get(), record.get()))) append_record();
        } else {
            while (detail::record_read_succeeded(bcf_read(file.get(), header.get(), record.get()))) append_record();
        }
        return results;
    }

    Resource resource_;
    bool binary_{};
    bool indexed_{};
    std::vector<SequenceInfo> sequences_;
    std::vector<std::string> samples_;
    std::string header_text_;
};

}  // namespace

std::unique_ptr<VariantReader> open_variants(const Resource& resource) {
    return std::make_unique<HtsVariantReader>(resource);
}

}  // namespace igv

