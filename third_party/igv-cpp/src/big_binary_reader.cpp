#include "igv/readers.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cctype>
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
#include <zlib.h>

#include "internal.hpp"

namespace igv {
namespace {

constexpr std::uint32_t bigwig_magic = 0x888FFC26U;
constexpr std::uint32_t bigbed_magic = 0x8789F2EBU;
constexpr std::uint32_t bptree_magic = 0x78CA8C91U;
constexpr std::uint32_t rptree_magic = 0x2468ACE0U;

enum class ByteOrder { little, big };

class Cursor {
public:
    Cursor(std::span<const std::byte> data, ByteOrder order) : data_(data), order_(order) {}

    template <typename T>
    T read() {
        static_assert(std::is_trivially_copyable_v<T>);
        if (position_ + sizeof(T) > data_.size()) truncated();
        T value{};
        std::memcpy(&value, data_.data() + position_, sizeof(T));
        position_ += sizeof(T);
        if constexpr (sizeof(T) > 1) {
            if ((order_ == ByteOrder::little) != (std::endian::native == std::endian::little)) {
                auto bytes = std::bit_cast<std::array<std::byte, sizeof(T)>>(value);
                std::reverse(bytes.begin(), bytes.end());
                value = std::bit_cast<T>(bytes);
            }
        }
        return value;
    }

    std::string fixed_string(std::size_t size) {
        if (position_ + size > data_.size()) truncated();
        const auto* chars = reinterpret_cast<const char*>(data_.data() + position_);
        std::size_t length = 0;
        while (length < size && chars[length] != '\0') ++length;
        position_ += size;
        return std::string(chars, length);
    }

    std::string c_string() {
        const auto begin = position_;
        while (position_ < data_.size() && data_[position_] != std::byte{0}) ++position_;
        if (position_ == data_.size()) truncated();
        const auto* chars = reinterpret_cast<const char*>(data_.data() + begin);
        std::string value(chars, position_ - begin);
        ++position_;
        return value;
    }

    [[nodiscard]] std::size_t remaining() const noexcept { return data_.size() - position_; }

private:
    [[noreturn]] static void truncated() {
        throw Error(ErrorCode::malformed_data, "truncated bigWig/bigBed structure");
    }

    std::span<const std::byte> data_;
    ByteOrder order_;
    std::size_t position_{};
};

class RandomAccessFile {
public:
    explicit RandomAccessFile(const Resource& resource) {
        if (!resource.http_headers.empty()) {
            throw Error(ErrorCode::unsupported_format, "custom headers are not supported for big binary resources");
        }
        file_.reset(hopen(resource.uri.c_str(), "r"));
        if (!file_) throw Error(ErrorCode::io_error, "could not open resource: " + resource.uri);
    }

    std::vector<std::byte> read(std::uint64_t offset, std::size_t size) {
        if (offset > static_cast<std::uint64_t>(std::numeric_limits<off_t>::max())) {
            throw Error(ErrorCode::io_error, "big binary offset exceeds platform limits");
        }
        if (hseek(file_.get(), static_cast<off_t>(offset), SEEK_SET) < 0) {
            throw Error(ErrorCode::io_error, "could not seek in big binary resource");
        }
        std::vector<std::byte> result(size);
        std::size_t completed = 0;
        while (completed < size) {
            const auto count = hread(file_.get(), result.data() + completed, size - completed);
            if (count <= 0) throw Error(ErrorCode::io_error, "short read in big binary resource");
            completed += static_cast<std::size_t>(count);
        }
        return result;
    }

private:
    struct Deleter {
        void operator()(hFILE* file) const noexcept { if (file != nullptr) (void)hclose(file); }
    };
    std::unique_ptr<hFILE, Deleter> file_;
};

struct Header {
    bool bigwig{};
    ByteOrder order{ByteOrder::little};
    std::uint16_t version{};
    std::uint16_t zoom_levels{};
    std::uint64_t chrom_tree_offset{};
    std::uint64_t full_data_offset{};
    std::uint64_t full_index_offset{};
    std::uint16_t field_count{};
    std::uint16_t defined_field_count{};
    std::uint64_t autosql_offset{};
    std::uint32_t uncompress_buffer_size{};
};

struct RTreeItem {
    std::uint32_t start_chrom{};
    std::uint32_t start_base{};
    std::uint32_t end_chrom{};
    std::uint32_t end_base{};
    std::uint64_t data_offset{};
    std::uint64_t data_size{};
};

struct RTreeNode {
    bool leaf{};
    std::vector<RTreeItem> items;
};

bool position_less(std::uint32_t chrom_a, std::uint32_t base_a,
                   std::uint32_t chrom_b, std::uint32_t base_b) {
    return chrom_a < chrom_b || (chrom_a == chrom_b && base_a < base_b);
}

bool overlaps(const RTreeItem& item, std::uint32_t chrom, std::uint32_t start, std::uint32_t end) {
    return position_less(item.start_chrom, item.start_base, chrom, end) &&
           position_less(chrom, start, item.end_chrom, item.end_base);
}

class BigBinaryFile {
public:
    explicit BigBinaryFile(Resource resource) : resource_(std::move(resource)), file_(resource_) {
        read_header();
        read_chromosome_tree();
        if (header_.autosql_offset != 0) read_autosql();
        read_rtree_header();
    }

    [[nodiscard]] bool bigwig() const noexcept { return header_.bigwig; }
    [[nodiscard]] const std::vector<std::string>& headers() const noexcept { return header_lines_; }

    std::vector<SignalValue> signal(const GenomicInterval& interval) {
        std::lock_guard lock(mutex_);
        const auto chrom = chromosome_id(interval.contig);
        if (!chrom) return {};
        const auto items = rtree_items(*chrom, interval);
        std::vector<SignalValue> result;
        for (const auto& item : items) decode_bigwig_block(block(item), *chrom, interval, result);
        std::sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
            return a.interval.start < b.interval.start;
        });
        return result;
    }

    std::vector<Feature> features(const GenomicInterval& interval) {
        std::lock_guard lock(mutex_);
        const auto chrom = chromosome_id(interval.contig);
        if (!chrom) return {};
        const auto items = rtree_items(*chrom, interval);
        std::vector<Feature> result;
        for (const auto& item : items) decode_bigbed_block(block(item), *chrom, interval, result);
        std::sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
            return a.interval.start < b.interval.start;
        });
        return result;
    }

    RecordBatch<SignalValue> signal_all(std::size_t max_records) {
        std::lock_guard lock(mutex_);
        RecordBatch<SignalValue> batch;
        batch.records.reserve(std::min<std::size_t>(max_records, 4096));
        std::uint64_t records_seen = 0;
        for (std::uint32_t chrom = 0; chrom < chromosomes_by_id_.size(); ++chrom) {
            const auto& [name, length] = chromosomes_by_id_[chrom];
            if (name.empty() || length == 0) continue;
            const GenomicInterval interval{name, 0, length};
            for (const auto& item : rtree_items(chrom, interval)) {
                std::vector<SignalValue> decoded;
                decode_bigwig_block(block(item), chrom, interval, decoded);
                for (SignalValue& record : decoded) {
                    ++records_seen;
                    if (batch.records.size() < max_records) {
                        batch.records.push_back(std::move(record));
                        continue;
                    }
                    batch.truncated = true;
                    if (max_records == 0) continue;
                    const std::uint64_t slot = reservoir_slot(records_seen);
                    if (slot < max_records) batch.records[static_cast<std::size_t>(slot)] = std::move(record);
                }
            }
        }
        sort_by_genome_position(batch.records);
        return batch;
    }

    RecordBatch<Feature> features_all(std::size_t max_records) {
        std::lock_guard lock(mutex_);
        RecordBatch<Feature> batch;
        batch.records.reserve(std::min<std::size_t>(max_records, 4096));
        std::uint64_t records_seen = 0;
        for (std::uint32_t chrom = 0; chrom < chromosomes_by_id_.size(); ++chrom) {
            const auto& [name, length] = chromosomes_by_id_[chrom];
            if (name.empty() || length == 0) continue;
            const GenomicInterval interval{name, 0, length};
            for (const auto& item : rtree_items(chrom, interval)) {
                std::vector<Feature> decoded;
                decode_bigbed_block(block(item), chrom, interval, decoded);
                for (Feature& record : decoded) {
                    ++records_seen;
                    if (batch.records.size() < max_records) {
                        batch.records.push_back(std::move(record));
                        continue;
                    }
                    batch.truncated = true;
                    if (max_records == 0) continue;
                    const std::uint64_t slot = reservoir_slot(records_seen);
                    if (slot < max_records) batch.records[static_cast<std::size_t>(slot)] = std::move(record);
                }
            }
        }
        sort_by_genome_position(batch.records);
        return batch;
    }

private:
    static std::uint64_t reservoir_slot(std::uint64_t records_seen) {
        // SplitMix64 gives deterministic, well-distributed reservoir choices so
        // capped overviews cover the complete file instead of a chromosome prefix.
        std::uint64_t value = records_seen + 0x9e3779b97f4a7c15ULL;
        value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
        value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
        value ^= value >> 31U;
        return value % records_seen;
    }

    template <typename Record>
    void sort_by_genome_position(std::vector<Record>& records) const {
        std::sort(records.begin(), records.end(), [this](const Record& a, const Record& b) {
            const auto a_id = chromosome_ids_.find(a.interval.contig);
            const auto b_id = chromosome_ids_.find(b.interval.contig);
            const std::uint32_t a_chrom = a_id == chromosome_ids_.end()
                ? std::numeric_limits<std::uint32_t>::max() : a_id->second;
            const std::uint32_t b_chrom = b_id == chromosome_ids_.end()
                ? std::numeric_limits<std::uint32_t>::max() : b_id->second;
            if (a_chrom != b_chrom) return a_chrom < b_chrom;
            if (a.interval.start != b.interval.start) return a.interval.start < b.interval.start;
            return a.interval.end < b.interval.end;
        });
    }

    void read_header() {
        const auto bytes = file_.read(0, 64);
        Cursor little(bytes, ByteOrder::little);
        const auto little_magic = little.read<std::uint32_t>();
        if (little_magic == bigwig_magic || little_magic == bigbed_magic) {
            header_.order = ByteOrder::little;
            header_.bigwig = little_magic == bigwig_magic;
        } else {
            Cursor big(bytes, ByteOrder::big);
            const auto big_magic = big.read<std::uint32_t>();
            if (big_magic != bigwig_magic && big_magic != bigbed_magic) {
                throw Error(ErrorCode::unsupported_format, "resource is not a bigWig or bigBed file");
            }
            header_.order = ByteOrder::big;
            header_.bigwig = big_magic == bigwig_magic;
        }
        Cursor cursor(bytes, header_.order);
        (void)cursor.read<std::uint32_t>();
        header_.version = cursor.read<std::uint16_t>();
        header_.zoom_levels = cursor.read<std::uint16_t>();
        header_.chrom_tree_offset = cursor.read<std::uint64_t>();
        header_.full_data_offset = cursor.read<std::uint64_t>();
        header_.full_index_offset = cursor.read<std::uint64_t>();
        header_.field_count = cursor.read<std::uint16_t>();
        header_.defined_field_count = cursor.read<std::uint16_t>();
        header_.autosql_offset = cursor.read<std::uint64_t>();
        (void)cursor.read<std::uint64_t>();
        header_.uncompress_buffer_size = cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint64_t>();
    }

    void read_chromosome_tree() {
        const auto header_bytes = file_.read(header_.chrom_tree_offset, 32);
        Cursor cursor(header_bytes, header_.order);
        if (cursor.read<std::uint32_t>() != bptree_magic) {
            throw Error(ErrorCode::malformed_data, "invalid chromosome B+ tree magic");
        }
        (void)cursor.read<std::uint32_t>();
        chrom_key_size_ = cursor.read<std::uint32_t>();
        chrom_value_size_ = cursor.read<std::uint32_t>();
        const auto item_count = cursor.read<std::uint64_t>();
        (void)cursor.read<std::uint64_t>();
        chromosomes_by_id_.reserve(static_cast<std::size_t>(item_count));
        walk_chromosome_node(header_.chrom_tree_offset + 32);
    }

    void walk_chromosome_node(std::uint64_t offset) {
        const auto node_header = file_.read(offset, 4);
        Cursor head(node_header, header_.order);
        const bool leaf = head.read<std::uint8_t>() == 1;
        (void)head.read<std::uint8_t>();
        const auto count = head.read<std::uint16_t>();
        const auto item_size = static_cast<std::size_t>(chrom_key_size_) + (leaf ? chrom_value_size_ : 8U);
        const auto bytes = file_.read(offset + 4, static_cast<std::size_t>(count) * item_size);
        Cursor cursor(bytes, header_.order);
        for (std::uint16_t i = 0; i < count; ++i) {
            auto name = cursor.fixed_string(chrom_key_size_);
            if (leaf) {
                if (chrom_value_size_ < 8) throw Error(ErrorCode::malformed_data, "invalid chromosome tree value size");
                const auto id = cursor.read<std::uint32_t>();
                const auto length = cursor.read<std::uint32_t>();
                for (std::uint32_t extra = 8; extra < chrom_value_size_; ++extra) (void)cursor.read<std::uint8_t>();
                chromosome_ids_.emplace(name, id);
                if (chromosomes_by_id_.size() <= id) chromosomes_by_id_.resize(static_cast<std::size_t>(id) + 1);
                chromosomes_by_id_[id] = {std::move(name), length};
            } else {
                const auto child = cursor.read<std::uint64_t>();
                walk_chromosome_node(child);
            }
        }
    }

    void read_autosql() {
        if (header_.full_data_offset <= header_.autosql_offset) return;
        const auto available = header_.full_data_offset - header_.autosql_offset;
        const auto size_to_read = static_cast<std::size_t>(std::min<std::uint64_t>(available, 65536));
        auto bytes = file_.read(header_.autosql_offset, size_to_read);
        const auto terminator = std::find(bytes.begin(), bytes.end(), std::byte{0});
        if (terminator == bytes.end()) return;
        const auto size = static_cast<std::size_t>(terminator - bytes.begin());
        autosql_.assign(reinterpret_cast<const char*>(bytes.data()), size);
        header_lines_.push_back(autosql_);
        std::size_t line_start = 0;
        while (line_start < autosql_.size()) {
            const auto line_end = autosql_.find('\n', line_start);
            auto line = std::string_view(autosql_).substr(line_start, line_end - line_start);
            line_start = line_end == std::string::npos ? autosql_.size() : line_end + 1;
            const auto semicolon = line.find(';');
            if (semicolon == std::string_view::npos) continue;
            line = line.substr(0, semicolon);
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back())) != 0) line.remove_suffix(1);
            const auto separator = line.find_last_of(" \t");
            if (separator != std::string_view::npos && separator + 1 < line.size()) {
                autosql_fields_.emplace_back(line.substr(separator + 1));
            }
        }
    }

    void read_rtree_header() {
        const auto bytes = file_.read(header_.full_index_offset, 48);
        Cursor cursor(bytes, header_.order);
        if (cursor.read<std::uint32_t>() != rptree_magic) {
            throw Error(ErrorCode::malformed_data, "invalid cirTree magic");
        }
        (void)cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint64_t>();
        (void)cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint64_t>();
        (void)cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint32_t>();
        rtree_root_offset_ = header_.full_index_offset + 48;
    }

    RTreeNode read_rtree_node(std::uint64_t offset) {
        const auto cached = rtree_cache_.find(offset);
        if (cached != rtree_cache_.end()) return cached->second;
        const auto head_bytes = file_.read(offset, 4);
        Cursor head(head_bytes, header_.order);
        RTreeNode node;
        node.leaf = head.read<std::uint8_t>() == 1;
        (void)head.read<std::uint8_t>();
        const auto count = head.read<std::uint16_t>();
        const std::size_t item_size = node.leaf ? 32 : 24;
        const auto bytes = file_.read(offset + 4, static_cast<std::size_t>(count) * item_size);
        Cursor cursor(bytes, header_.order);
        node.items.reserve(count);
        for (std::uint16_t i = 0; i < count; ++i) {
            RTreeItem item;
            item.start_chrom = cursor.read<std::uint32_t>();
            item.start_base = cursor.read<std::uint32_t>();
            item.end_chrom = cursor.read<std::uint32_t>();
            item.end_base = cursor.read<std::uint32_t>();
            item.data_offset = cursor.read<std::uint64_t>();
            if (node.leaf) item.data_size = cursor.read<std::uint64_t>();
            node.items.push_back(item);
        }
        rtree_cache_.emplace(offset, node);
        return node;
    }

    void walk_rtree(std::uint64_t offset, std::uint32_t chrom, std::uint32_t start,
                    std::uint32_t end, std::vector<RTreeItem>& result) {
        const auto node = read_rtree_node(offset);
        for (const auto& item : node.items) {
            if (!overlaps(item, chrom, start, end)) continue;
            if (node.leaf) result.push_back(item);
            else walk_rtree(item.data_offset, chrom, start, end, result);
        }
    }

    std::vector<RTreeItem> rtree_items(std::uint32_t chrom, const GenomicInterval& interval) {
        if (interval.start > std::numeric_limits<std::uint32_t>::max() ||
            interval.end > std::numeric_limits<std::uint32_t>::max()) {
            throw Error(ErrorCode::invalid_argument, "bigWig/bigBed coordinates exceed 32-bit format limits");
        }
        std::vector<RTreeItem> result;
        walk_rtree(rtree_root_offset_, chrom, static_cast<std::uint32_t>(interval.start),
                   static_cast<std::uint32_t>(interval.end), result);
        return result;
    }

    std::optional<std::uint32_t> chromosome_id(std::string_view name) const {
        auto found = chromosome_ids_.find(name);
        if (found != chromosome_ids_.end()) return found->second;
        if (name.starts_with("chr")) found = chromosome_ids_.find(name.substr(3));
        else found = chromosome_ids_.find("chr" + std::string(name));
        return found == chromosome_ids_.end() ? std::nullopt : std::optional(found->second);
    }

    std::vector<std::byte> block(const RTreeItem& item) {
        auto bytes = file_.read(item.data_offset, static_cast<std::size_t>(item.data_size));
        if (header_.uncompress_buffer_size == 0) return bytes;
        std::vector<std::byte> output(header_.uncompress_buffer_size);
        uLongf size = static_cast<uLongf>(output.size());
        const auto status = uncompress(
            reinterpret_cast<Bytef*>(output.data()), &size,
            reinterpret_cast<const Bytef*>(bytes.data()), static_cast<uLong>(bytes.size()));
        if (status != Z_OK) throw Error(ErrorCode::malformed_data, "could not decompress big binary data block");
        output.resize(static_cast<std::size_t>(size));
        return output;
    }

    void decode_bigwig_block(const std::vector<std::byte>& bytes, std::uint32_t requested_chrom,
                             const GenomicInterval& query, std::vector<SignalValue>& result) const {
        Cursor cursor(bytes, header_.order);
        const auto chrom = cursor.read<std::uint32_t>();
        const auto block_start = cursor.read<std::uint32_t>();
        (void)cursor.read<std::uint32_t>();
        const auto step = cursor.read<std::uint32_t>();
        const auto span = cursor.read<std::uint32_t>();
        const auto type = cursor.read<std::uint8_t>();
        (void)cursor.read<std::uint8_t>();
        const auto count = cursor.read<std::uint16_t>();
        for (std::uint16_t i = 0; i < count; ++i) {
            std::uint32_t start{};
            std::uint32_t end{};
            float value{};
            if (type == 1) {
                start = cursor.read<std::uint32_t>();
                end = cursor.read<std::uint32_t>();
                value = cursor.read<float>();
            } else if (type == 2) {
                start = cursor.read<std::uint32_t>();
                end = start + span;
                value = cursor.read<float>();
            } else if (type == 3) {
                start = block_start + static_cast<std::uint32_t>(i) * step;
                end = start + span;
                value = cursor.read<float>();
            } else {
                throw Error(ErrorCode::malformed_data, "unknown bigWig section type");
            }
            if (chrom == requested_chrom && static_cast<std::int64_t>(start) < query.end &&
                query.start < static_cast<std::int64_t>(end)) {
                result.push_back({{query.contig, start, end}, value});
            }
        }
    }

    Feature decode_bed_fields(std::uint32_t chrom, std::uint32_t start, std::uint32_t end,
                              std::string fields) const {
        const auto name = chrom < chromosomes_by_id_.size() ? chromosomes_by_id_[chrom].first : std::string{};
        Feature feature;
        feature.interval = {name, start, end};
        feature.type = "bigBed";
        const auto columns = detail::split(fields, '\t');
        // Only the fields counted as defined BED columns have standard BED
        // semantics.  For example narrowPeak bigBed files define BED6 and use
        // column 7 onward for floating-point peak attributes, not thickStart.
        if (header_.defined_field_count >= 4 && !columns.empty() && columns[0] != ".") {
            feature.name = std::string(columns[0]);
        }
        if (header_.defined_field_count >= 5 && columns.size() > 1 && columns[1] != ".") {
            feature.score = detail::parse_double(columns[1], "score");
        }
        if (header_.defined_field_count >= 6 && columns.size() > 2) feature.strand = parse_strand(columns[2]);
        if (header_.defined_field_count >= 7 && columns.size() > 3) {
            feature.thick_start = detail::parse_integer<std::int64_t>(columns[3], "thickStart");
        }
        if (header_.defined_field_count >= 8 && columns.size() > 4) {
            feature.thick_end = detail::parse_integer<std::int64_t>(columns[4], "thickEnd");
        }
        if (header_.defined_field_count >= 9 && columns.size() > 5) feature.color = std::string(columns[5]);
        if (header_.defined_field_count >= 12 && columns.size() >= 9) {
            const auto block_count = detail::parse_integer<std::size_t>(columns[6], "blockCount");
            const auto sizes = detail::split(columns[7], ',');
            const auto starts = detail::split(columns[8], ',');
            if (sizes.size() < block_count || starts.size() < block_count) {
                throw Error(ErrorCode::malformed_data, "bigBed blockCount exceeds block arrays");
            }
            for (std::size_t i = 0; i < block_count; ++i) {
                const auto block_start = static_cast<std::int64_t>(start) + detail::parse_integer<std::int64_t>(starts[i], "blockStart");
                const auto block_size = detail::parse_integer<std::int64_t>(sizes[i], "blockSize");
                feature.blocks.push_back({name, block_start, block_start + block_size});
            }
        }
        const auto standard_fields = header_.defined_field_count >= 3
                                         ? static_cast<std::size_t>(header_.defined_field_count - 3)
                                         : 0;
        for (std::size_t i = standard_fields; i < columns.size(); ++i) {
            const auto absolute_field = i + 3;
            const auto key = absolute_field < autosql_fields_.size()
                                 ? autosql_fields_[absolute_field]
                                 : "column" + std::to_string(i + 4);
            feature.attributes.emplace(key, columns[i]);
        }
        feature.raw_record = name + "\t" + std::to_string(start) + "\t" + std::to_string(end);
        if (!fields.empty()) feature.raw_record += "\t" + fields;
        return feature;
    }

    void decode_bigbed_block(const std::vector<std::byte>& bytes, std::uint32_t requested_chrom,
                             const GenomicInterval& query, std::vector<Feature>& result) const {
        Cursor cursor(bytes, header_.order);
        while (cursor.remaining() >= 13) {
            const auto chrom = cursor.read<std::uint32_t>();
            const auto start = cursor.read<std::uint32_t>();
            const auto end = cursor.read<std::uint32_t>();
            auto fields = cursor.c_string();
            if (chrom == requested_chrom && static_cast<std::int64_t>(start) < query.end &&
                query.start < static_cast<std::int64_t>(end)) {
                result.push_back(decode_bed_fields(chrom, start, end, std::move(fields)));
            }
        }
    }

    Resource resource_;
    RandomAccessFile file_;
    Header header_;
    std::uint32_t chrom_key_size_{};
    std::uint32_t chrom_value_size_{};
    std::map<std::string, std::uint32_t, std::less<>> chromosome_ids_;
    std::vector<std::pair<std::string, std::uint32_t>> chromosomes_by_id_;
    std::uint64_t rtree_root_offset_{};
    std::map<std::uint64_t, RTreeNode> rtree_cache_;
    std::string autosql_;
    std::vector<std::string> autosql_fields_;
    std::vector<std::string> header_lines_;
    std::mutex mutex_;
};

class BigWigReader final : public SignalReader {
public:
    explicit BigWigReader(Resource resource) : file_(std::move(resource)) {
        if (!file_.bigwig()) throw Error(ErrorCode::unsupported_format, "bigBed passed to open_bigwig");
    }
    std::vector<SignalValue> get(const GenomicInterval& interval) const override {
        interval.validate();
        return file_.signal(interval);
    }
    RecordBatch<SignalValue> read_all(std::size_t max_records) const override {
        return file_.signal_all(max_records);
    }
private:
    mutable BigBinaryFile file_;
};

class BigBedReader final : public FeatureReader {
public:
    explicit BigBedReader(Resource resource) : file_(std::move(resource)) {
        if (file_.bigwig()) throw Error(ErrorCode::unsupported_format, "bigWig passed to open_bigbed");
    }
    const std::vector<std::string>& header_lines() const noexcept override { return file_.headers(); }
    std::vector<Feature> get(const GenomicInterval& interval) const override {
        interval.validate();
        return file_.features(interval);
    }
    RecordBatch<Feature> read_all(std::size_t max_records) const override {
        return file_.features_all(max_records);
    }
private:
    mutable BigBinaryFile file_;
};

}  // namespace

std::unique_ptr<SignalReader> open_bigwig(const Resource& resource) {
    return std::make_unique<BigWigReader>(resource);
}

std::unique_ptr<FeatureReader> open_bigbed(const Resource& resource) {
    return std::make_unique<BigBedReader>(resource);
}

}  // namespace igv
