#include "igv/readers.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <htslib/hfile.h>

#include "igv/error.hpp"

namespace igv {
namespace {

constexpr std::uint32_t twobit_magic = 0x1A412743U;
enum class ByteOrder { little, big };

template <typename T>
T decode(std::span<const std::byte> bytes, ByteOrder order) {
    if (bytes.size() < sizeof(T)) throw Error(ErrorCode::malformed_data, "truncated 2bit value");
    T value{};
    std::memcpy(&value, bytes.data(), sizeof(T));
    if constexpr (sizeof(T) > 1) {
        if ((order == ByteOrder::little) != (std::endian::native == std::endian::little)) {
            auto raw = std::bit_cast<std::array<std::byte, sizeof(T)>>(value);
            std::reverse(raw.begin(), raw.end());
            value = std::bit_cast<T>(raw);
        }
    }
    return value;
}

struct Block {
    std::uint32_t start{};
    std::uint32_t end{};
};

struct SequenceRecord {
    std::uint64_t offset{};
    std::uint32_t length{};
    std::uint64_t packed_offset{};
    std::vector<Block> n_blocks;
    std::vector<Block> mask_blocks;
    bool metadata_loaded{};
};

class TwoBitReader final : public ReferenceReader {
public:
    explicit TwoBitReader(Resource resource) : resource_(std::move(resource)) {
        if (!resource_.http_headers.empty()) {
            throw Error(ErrorCode::unsupported_format, "custom headers are not supported for 2bit resources");
        }
        file_.reset(hopen(resource_.uri.c_str(), "r"));
        if (!file_) throw Error(ErrorCode::io_error, "could not open 2bit resource: " + resource_.uri);
        load_index();
    }

    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept override { return sequences_; }

    [[nodiscard]] std::string get(const GenomicInterval& interval) const override {
        interval.validate();
        std::lock_guard lock(mutex_);
        auto found = records_.find(interval.contig);
        if (found == records_.end()) {
            const auto alias = interval.contig.starts_with("chr")
                                   ? interval.contig.substr(3)
                                   : "chr" + interval.contig;
            found = records_.find(alias);
        }
        if (found == records_.end()) {
            throw Error(ErrorCode::not_found, "sequence not found in 2bit resource: " + interval.contig);
        }
        auto& record = found->second;
        load_metadata(record);
        const auto end = std::min<std::int64_t>(interval.end, record.length);
        if (end <= interval.start) return {};

        const auto first_byte = static_cast<std::uint64_t>(interval.start / 4);
        const auto last_byte = static_cast<std::uint64_t>((end - 1) / 4);
        const auto packed = read(record.packed_offset + first_byte,
                                 static_cast<std::size_t>(last_byte - first_byte + 1));
        static constexpr std::array<char, 4> bases{'T', 'C', 'A', 'G'};
        std::string result(static_cast<std::size_t>(end - interval.start), 'N');
        for (std::int64_t position = interval.start; position < end; ++position) {
            if (in_block(record.n_blocks, static_cast<std::uint32_t>(position))) continue;
            const auto byte_index = static_cast<std::size_t>(position / 4 - static_cast<std::int64_t>(first_byte));
            const auto packed_value = std::to_integer<std::uint8_t>(packed[byte_index]);
            const auto shift = static_cast<unsigned>(6 - 2 * (position % 4));
            char base = bases[(packed_value >> shift) & 0x3U];
            if (in_block(record.mask_blocks, static_cast<std::uint32_t>(position))) {
                base = static_cast<char>(std::tolower(static_cast<unsigned char>(base)));
            }
            result[static_cast<std::size_t>(position - interval.start)] = base;
        }
        return result;
    }

private:
    struct Deleter {
        void operator()(hFILE* file) const noexcept { if (file != nullptr) (void)hclose(file); }
    };

    std::vector<std::byte> read(std::uint64_t offset, std::size_t size) const {
        if (offset > static_cast<std::uint64_t>(std::numeric_limits<off_t>::max()) ||
            hseek(file_.get(), static_cast<off_t>(offset), SEEK_SET) < 0) {
            throw Error(ErrorCode::io_error, "could not seek in 2bit resource");
        }
        std::vector<std::byte> result(size);
        std::size_t complete = 0;
        while (complete < size) {
            const auto count = hread(file_.get(), result.data() + complete, size - complete);
            if (count <= 0) throw Error(ErrorCode::io_error, "short read in 2bit resource");
            complete += static_cast<std::size_t>(count);
        }
        return result;
    }

    std::uint32_t read_u32(std::uint64_t offset) const {
        const auto bytes = read(offset, 4);
        return decode<std::uint32_t>(bytes, order_);
    }

    void load_index() {
        const auto header = read(0, 16);
        const auto little_magic = decode<std::uint32_t>(header, ByteOrder::little);
        if (little_magic == twobit_magic) order_ = ByteOrder::little;
        else if (decode<std::uint32_t>(header, ByteOrder::big) == twobit_magic) order_ = ByteOrder::big;
        else throw Error(ErrorCode::unsupported_format, "resource is not a 2bit file");
        if (decode<std::uint32_t>(std::span(header).subspan(4), order_) != 0) {
            throw Error(ErrorCode::unsupported_format, "unsupported 2bit version");
        }
        const auto sequence_count = decode<std::uint32_t>(std::span(header).subspan(8), order_);
        std::uint64_t position = 16;
        for (std::uint32_t i = 0; i < sequence_count; ++i) {
            const auto name_size_bytes = read(position, 1);
            const auto name_size = std::to_integer<std::uint8_t>(name_size_bytes[0]);
            ++position;
            const auto entry = read(position, static_cast<std::size_t>(name_size) + 4);
            std::string name(reinterpret_cast<const char*>(entry.data()), name_size);
            const auto offset = decode<std::uint32_t>(std::span(entry).subspan(name_size), order_);
            position += static_cast<std::uint64_t>(name_size) + 4;
            const auto length = read_u32(offset);
            sequences_.push_back({name, length});
            SequenceRecord record;
            record.offset = offset;
            record.length = length;
            records_.emplace(std::move(name), std::move(record));
        }
    }

    void load_metadata(SequenceRecord& record) const {
        if (record.metadata_loaded) return;
        const auto n_count = read_u32(record.offset + 4);
        std::uint64_t position = record.offset + 8;
        const auto n_starts = read(position, static_cast<std::size_t>(n_count) * 4);
        position += static_cast<std::uint64_t>(n_count) * 4;
        const auto n_sizes = read(position, static_cast<std::size_t>(n_count) * 4);
        position += static_cast<std::uint64_t>(n_count) * 4;
        record.n_blocks.reserve(n_count);
        for (std::uint32_t i = 0; i < n_count; ++i) {
            const auto offset = static_cast<std::size_t>(i) * 4;
            const auto start = decode<std::uint32_t>(std::span(n_starts).subspan(offset), order_);
            const auto size = decode<std::uint32_t>(std::span(n_sizes).subspan(offset), order_);
            record.n_blocks.push_back({start, start + size});
        }

        const auto mask_count = read_u32(position);
        position += 4;
        const auto mask_starts = read(position, static_cast<std::size_t>(mask_count) * 4);
        position += static_cast<std::uint64_t>(mask_count) * 4;
        const auto mask_sizes = read(position, static_cast<std::size_t>(mask_count) * 4);
        position += static_cast<std::uint64_t>(mask_count) * 4;
        record.mask_blocks.reserve(mask_count);
        for (std::uint32_t i = 0; i < mask_count; ++i) {
            const auto offset = static_cast<std::size_t>(i) * 4;
            const auto start = decode<std::uint32_t>(std::span(mask_starts).subspan(offset), order_);
            const auto size = decode<std::uint32_t>(std::span(mask_sizes).subspan(offset), order_);
            record.mask_blocks.push_back({start, start + size});
        }
        if (read_u32(position) != 0) throw Error(ErrorCode::malformed_data, "nonzero 2bit reserved field");
        record.packed_offset = position + 4;
        record.metadata_loaded = true;
    }

    static bool in_block(const std::vector<Block>& blocks, std::uint32_t position) {
        const auto found = std::upper_bound(blocks.begin(), blocks.end(), position,
                                            [](std::uint32_t value, const Block& block) {
                                                return value < block.start;
                                            });
        if (found == blocks.begin()) return false;
        const auto& block = *std::prev(found);
        return block.start <= position && position < block.end;
    }

    Resource resource_;
    mutable std::unique_ptr<hFILE, Deleter> file_;
    ByteOrder order_{ByteOrder::little};
    std::vector<SequenceInfo> sequences_;
    mutable std::map<std::string, SequenceRecord, std::less<>> records_;
    mutable std::mutex mutex_;
};

}  // namespace

std::unique_ptr<ReferenceReader> open_twobit(const Resource& resource) {
    return std::make_unique<TwoBitReader>(resource);
}

}  // namespace igv
