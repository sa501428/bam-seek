#include "igv/readers.hpp"

#include <cstdlib>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include <htslib/faidx.h>

#include "igv/error.hpp"

namespace igv {
namespace {

struct FaidxDeleter {
    void operator()(faidx_t* index) const noexcept {
        if (index != nullptr) fai_destroy(index);
    }
};

class FastaReader final : public ReferenceReader {
public:
    explicit FastaReader(Resource resource) : resource_(std::move(resource)) {
        const char* index = resource_.index_uri ? resource_.index_uri->c_str() : nullptr;
        const int flags = resource_.remote() ? 0 : FAI_CREATE;
        index_.reset(fai_load3(resource_.uri.c_str(), index, nullptr, flags));
        if (!index_) {
            throw Error(ErrorCode::missing_index,
                        "could not load FASTA or its FAI/GZI indexes: " + resource_.uri);
        }

        const int count = faidx_nseq(index_.get());
        sequences_.reserve(static_cast<std::size_t>(count));
        for (int i = 0; i < count; ++i) {
            const char* name = faidx_iseq(index_.get(), i);
            if (name != nullptr) sequences_.push_back({name, faidx_seq_len64(index_.get(), name)});
        }
    }

    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept override {
        return sequences_;
    }

    [[nodiscard]] std::string get(const GenomicInterval& interval) const override {
        interval.validate();
        if (interval.start == interval.end) return {};
        std::lock_guard lock(mutex_);
        hts_pos_t length = 0;
        std::unique_ptr<char, decltype(&std::free)> sequence(
            faidx_fetch_seq64(index_.get(), interval.contig.c_str(), interval.start, interval.end - 1, &length),
            &std::free);
        if (!sequence || length < 0) {
            throw Error(ErrorCode::not_found,
                        "sequence or interval not found in FASTA: " + interval.contig);
        }
        return std::string(sequence.get(), static_cast<std::size_t>(length));
    }

private:
    Resource resource_;
    std::unique_ptr<faidx_t, FaidxDeleter> index_;
    std::vector<SequenceInfo> sequences_;
    mutable std::mutex mutex_;
};

}  // namespace

std::unique_ptr<ReferenceReader> open_fasta(const Resource& resource) {
    return std::make_unique<FastaReader>(resource);
}

}  // namespace igv

