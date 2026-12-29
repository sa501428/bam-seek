#include "igv/readers.hpp"

#include <cstdint>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/sam.h>

#include "internal.hpp"

namespace igv {
namespace {

struct SamHeaderDeleter {
    void operator()(sam_hdr_t* header) const noexcept {
        if (header != nullptr) sam_hdr_destroy(header);
    }
};

struct HtsIndexDeleter {
    void operator()(hts_idx_t* index) const noexcept {
        if (index != nullptr) hts_idx_destroy(index);
    }
};

struct BamRecordDeleter {
    void operator()(bam1_t* record) const noexcept {
        if (record != nullptr) bam_destroy1(record);
    }
};

void configure_reference(htsFile* file, const Resource& resource) {
    if (resource.reference_uri && hts_set_fai_filename(file, resource.reference_uri->c_str()) != 0) {
        throw Error(ErrorCode::io_error, "could not configure CRAM reference: " + *resource.reference_uri);
    }
}

Alignment convert_alignment(const sam_hdr_t* header, const bam1_t* record) {
    Alignment result;
    const int tid = record->core.tid;
    if (tid >= 0) {
        const char* contig = sam_hdr_tid2name(header, tid);
        const auto start = record->core.pos;
        result.interval = {contig == nullptr ? "*" : contig, start, std::max(start + 1, bam_endpos(record))};
    } else {
        result.interval = {"*", 0, 0};
    }
    result.name = bam_get_qname(record);
    result.flags = record->core.flag;
    result.mapping_quality = record->core.qual;
    result.template_length = record->core.isize;

    const auto* cigar = bam_get_cigar(record);
    result.cigar.reserve(record->core.n_cigar);
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        result.cigar.push_back({bam_cigar_opchr(cigar[i]), bam_cigar_oplen(cigar[i])});
    }

    if (record->core.mtid >= 0 && record->core.mpos >= 0) {
        const char* mate_contig = sam_hdr_tid2name(header, record->core.mtid);
        if (mate_contig != nullptr) {
            result.mate = GenomicInterval{mate_contig, record->core.mpos, record->core.mpos + 1};
        }
    }

    const auto sequence_length = static_cast<std::size_t>(record->core.l_qseq);
    result.sequence.resize(sequence_length);
    const auto* encoded_sequence = bam_get_seq(record);
    for (std::size_t i = 0; i < sequence_length; ++i) {
        result.sequence[i] = seq_nt16_str[bam_seqi(encoded_sequence, i)];
    }
    const auto* encoded_quality = bam_get_qual(record);
    if (sequence_length > 0 && encoded_quality[0] != 0xffU) {
        result.qualities.resize(sequence_length);
        for (std::size_t i = 0; i < sequence_length; ++i) {
            result.qualities[i] = static_cast<char>(encoded_quality[i] + 33U);
        }
    }

    detail::KString formatted;
    if (sam_format1(header, record, formatted.get()) < 0) {
        throw Error(ErrorCode::malformed_data, "could not format alignment record");
    }
    result.raw_record = std::string(formatted.view());
    const auto fields = detail::split(result.raw_record, '\t');
    for (std::size_t i = 11; i < fields.size(); ++i) {
        const auto first = fields[i].find(':');
        const auto second = first == std::string_view::npos ? first : fields[i].find(':', first + 1);
        if (first == 2 && second == 4) {
            result.tags.push_back({
                std::string(fields[i].substr(0, 2)),
                fields[i][3],
                std::string(fields[i].substr(5))});
        }
    }
    return result;
}

class HtsAlignmentReader final : public AlignmentReader {
public:
    explicit HtsAlignmentReader(Resource resource) : resource_(std::move(resource)) {
        file_ = detail::open_hts(resource_);
        configure_reference(file_.get(), resource_);
        header_.reset(sam_hdr_read(file_.get()));
        if (!header_) throw Error(ErrorCode::malformed_data, "could not read alignment header: " + resource_.uri);

        const char* text = sam_hdr_str(header_.get());
        if (text != nullptr) header_text_ = text;
        const int count = sam_hdr_nref(header_.get());
        sequences_.reserve(static_cast<std::size_t>(count));
        for (int tid = 0; tid < count; ++tid) {
            const char* name = sam_hdr_tid2name(header_.get(), tid);
            if (name != nullptr) sequences_.push_back({name, sam_hdr_tid2len(header_.get(), tid)});
        }

        index_.reset(sam_index_load3(
            file_.get(), resource_.uri.c_str(),
            resource_.index_uri ? resource_.index_uri->c_str() : nullptr,
            HTS_IDX_SILENT_FAIL));
    }

    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept override { return sequences_; }
    [[nodiscard]] const std::string& header_text() const noexcept override { return header_text_; }
    [[nodiscard]] bool indexed() const noexcept override { return index_ != nullptr; }

    [[nodiscard]] std::vector<Alignment> get(const GenomicInterval& interval) const override {
        interval.validate();
        if (interval.start == interval.end) return {};
        std::lock_guard lock(mutex_);
        if (index_) return indexed_query(interval);
        return scan_query(interval);
    }

private:
    std::vector<Alignment> indexed_query(const GenomicInterval& interval) const {
        std::vector<Alignment> results;
        const int tid = sam_hdr_name2tid(header_.get(), interval.contig.c_str());
        if (tid < 0) return results;
        detail::HtsIteratorPtr iterator(sam_itr_queryi(index_.get(), tid, interval.start, interval.end));
        if (!iterator) return results;
        std::unique_ptr<bam1_t, BamRecordDeleter> record(bam_init1());
        while (detail::record_read_succeeded(sam_itr_next(file_.get(), iterator.get(), record.get()))) {
            results.push_back(convert_alignment(header_.get(), record.get()));
        }
        return results;
    }

    std::vector<Alignment> scan_query(const GenomicInterval& interval) const {
        auto file = detail::open_hts(resource_);
        configure_reference(file.get(), resource_);
        std::unique_ptr<sam_hdr_t, SamHeaderDeleter> header(sam_hdr_read(file.get()));
        if (!header) throw Error(ErrorCode::malformed_data, "could not read alignment header: " + resource_.uri);
        std::unique_ptr<bam1_t, BamRecordDeleter> record(bam_init1());
        std::vector<Alignment> results;
        while (detail::record_read_succeeded(sam_read1(file.get(), header.get(), record.get()))) {
            if (record->core.tid < 0) continue;
            const char* contig = sam_hdr_tid2name(header.get(), record->core.tid);
            const auto start = record->core.pos;
            const auto end = std::max(start + 1, bam_endpos(record.get()));
            if (contig != nullptr && interval.contig == contig && start < interval.end && interval.start < end) {
                results.push_back(convert_alignment(header.get(), record.get()));
            }
        }
        return results;
    }

    Resource resource_;
    mutable detail::HtsFilePtr file_;
    std::unique_ptr<sam_hdr_t, SamHeaderDeleter> header_;
    std::unique_ptr<hts_idx_t, HtsIndexDeleter> index_;
    std::vector<SequenceInfo> sequences_;
    std::string header_text_;
    mutable std::mutex mutex_;
};

}  // namespace

std::unique_ptr<AlignmentReader> open_alignments(const Resource& resource) {
    return std::make_unique<HtsAlignmentReader>(resource);
}

}  // namespace igv

