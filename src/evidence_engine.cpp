#include <bamseek/evidence.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace bamseek {
namespace {

constexpr std::uint16_t flag_unmapped = 0x4;
constexpr std::uint16_t flag_reverse = 0x10;
constexpr std::uint16_t flag_paired = 0x1;
constexpr std::uint16_t flag_proper_pair = 0x2;
constexpr std::uint16_t flag_first_mate = 0x40;
constexpr std::uint16_t flag_second_mate = 0x80;
constexpr std::uint16_t flag_secondary = 0x100;
constexpr std::uint16_t flag_qc_fail = 0x200;
constexpr std::uint16_t flag_duplicate = 0x400;
constexpr std::uint16_t flag_supplementary = 0x800;

bool allowed_resource_uri(const std::string& uri) {
    return uri.find("://") == std::string::npos || uri.starts_with("https://");
}

bool allowed_resource_uri(const std::optional<std::string>& uri) {
    return !uri || allowed_resource_uri(*uri);
}

void validate_filters(const FilterSettings& filters) {
    if (filters.minimum_mapping_quality < 0 || filters.minimum_mapping_quality > 255
        || filters.minimum_base_quality < 0 || filters.minimum_base_quality > 255
        || filters.minimum_alternate_reads < 1 || filters.minimum_alternate_molecules < 1
        || filters.minimum_phasing_support < 1
        || !std::isfinite(filters.minimum_variant_allele_fraction)
        || filters.minimum_variant_allele_fraction < 0.0 || filters.minimum_variant_allele_fraction > 1.0
        || !std::isfinite(filters.maximum_phasing_conflict_fraction)
        || filters.maximum_phasing_conflict_fraction < 0.0 || filters.maximum_phasing_conflict_fraction > 1.0) {
        throw std::invalid_argument("Evidence filter settings are outside their valid ranges.");
    }
    if (filters.molecule_mode != MoleculeMode::raw_reads && filters.molecule_mode != MoleculeMode::auto_detect
        && filters.molecule_mode != MoleculeMode::selected_tag) {
        throw std::invalid_argument("Unknown molecule grouping mode.");
    }
    if (filters.molecule_mode == MoleculeMode::selected_tag
        && (filters.molecule_tag.size() != 2 || !std::isalpha(static_cast<unsigned char>(filters.molecule_tag[0]))
            || !std::isalnum(static_cast<unsigned char>(filters.molecule_tag[1])))) {
        throw std::invalid_argument("A selected BAM tag must contain exactly two valid tag characters.");
    }
}

void validate_variant_shape(const VariantQuery& query) {
    const auto valid_allele = [](const std::string& allele) {
        return !allele.empty() && allele.size() <= 10000 && std::all_of(allele.begin(), allele.end(), [](unsigned char base) {
            return base == 'A' || base == 'C' || base == 'G' || base == 'T' || base == 'N';
        });
    };
    // Any REF/ALT shape is supported: SNVs, MNPs, anchored indels, and
    // complex or unanchored changes such as delins.
    if (query.contig.empty() || query.position < 0 || !valid_allele(query.reference) || !valid_allele(query.alternate)
        || query.reference == query.alternate) {
        throw std::invalid_argument("Variant query is invalid: REF and ALT must be different A/C/G/T/N alleles.");
    }
}

std::string contig_key(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(), [](const unsigned char character) {
        return static_cast<char>(std::tolower(character));
    });
    if (name.starts_with("chr")) name.erase(0, 3);
    if (name == "m") name = "mt";
    return name;
}

std::optional<std::string> resolve_contig(
    const std::vector<igv::SequenceInfo>& sequences,
    const std::string& requested) {
    const auto exact = std::find_if(sequences.begin(), sequences.end(), [&](const auto& sequence) {
        return sequence.name == requested;
    });
    if (exact != sequences.end()) return exact->name;

    const auto key = contig_key(requested);
    std::optional<std::string> match;
    for (const auto& sequence : sequences) {
        if (contig_key(sequence.name) != key) continue;
        if (match) return std::nullopt;  // Do not guess if a header contains ambiguous aliases.
        match = sequence.name;
    }
    return match;
}

std::unique_ptr<igv::AlignmentReader> open_allowed_alignments(const igv::Resource& resource) {
    if (!allowed_resource_uri(resource.uri) || !allowed_resource_uri(resource.index_uri) || !allowed_resource_uri(resource.reference_uri)) {
        throw std::runtime_error("BAM Seek accepts local paths and HTTPS resources only; HTTP and other URL schemes are not permitted.");
    }
    return igv::open_alignments(resource);
}

// An alignment reader backed by several independent htslib handles on the
// same resource. Each igv reader serialises its queries behind a mutex, so one
// handle limits a BAM to one query at a time; the pool lets concurrent
// evaluations of the same BAM decode in parallel. Extra handles are opened
// lazily, only when every open handle is busy.
class PooledAlignmentReader final : public igv::AlignmentReader {
public:
    PooledAlignmentReader(igv::Resource resource, std::unique_ptr<igv::AlignmentReader> first, const std::size_t limit)
        : resource_(std::move(resource)), primary_(first.get()), limit_(std::max<std::size_t>(1, limit)) {
        idle_.push_back(first.get());
        owned_.push_back(std::move(first));
    }

    [[nodiscard]] const std::vector<igv::SequenceInfo>& sequences() const noexcept override { return primary_->sequences(); }
    [[nodiscard]] const std::string& header_text() const noexcept override { return primary_->header_text(); }
    [[nodiscard]] bool indexed() const noexcept override { return primary_->indexed(); }

    [[nodiscard]] std::vector<igv::Alignment> get(const igv::GenomicInterval& interval) const override {
        auto* handle = acquire();
        struct Release {
            const PooledAlignmentReader* pool;
            igv::AlignmentReader* handle;
            ~Release() { pool->release(handle); }
        } release{this, handle};
        return handle->get(interval);
    }

private:
    igv::AlignmentReader* acquire() const {
        std::unique_lock lock(mutex_);
        for (;;) {
            if (!idle_.empty()) {
                auto* handle = idle_.back();
                idle_.pop_back();
                return handle;
            }
            if (owned_.size() + opening_ < limit_) break;
            available_.wait(lock);
        }
        ++opening_;
        lock.unlock();
        std::unique_ptr<igv::AlignmentReader> handle;
        try {
            handle = igv::open_alignments(resource_);
        } catch (...) {
            handle.reset();
        }
        lock.lock();
        --opening_;
        if (!handle || !handle->indexed()) {
            // Could not open another handle: stop growing and share the ones we have.
            limit_ = owned_.size();
            available_.notify_all();
            available_.wait(lock, [this] { return !idle_.empty(); });
            auto* shared = idle_.back();
            idle_.pop_back();
            return shared;
        }
        owned_.push_back(std::move(handle));
        return owned_.back().get();
    }

    void release(igv::AlignmentReader* handle) const {
        {
            std::lock_guard lock(mutex_);
            idle_.push_back(handle);
        }
        available_.notify_one();
    }

    igv::Resource resource_;
    igv::AlignmentReader* primary_;
    mutable std::mutex mutex_;
    mutable std::condition_variable available_;
    mutable std::vector<std::unique_ptr<igv::AlignmentReader>> owned_;
    mutable std::vector<igv::AlignmentReader*> idle_;
    mutable std::size_t opening_{};
    mutable std::size_t limit_;
};

std::size_t reader_handle_limit(const igv::Resource& resource) {
    const auto hardware = std::max(1U, std::thread::hardware_concurrency());
    // Every handle on a remote BAM fetches its own index, so keep those few.
    const bool remote = resource.uri.find("://") != std::string::npos;
    return remote ? std::min<std::size_t>(3, hardware) : std::min<std::size_t>(8, hardware);
}

struct ReadLayout {
    struct Insertion {
        std::string sequence;
        std::vector<int> qualities;
    };
    struct Deletion {
        igv::GenomicInterval interval;
        bool reference_skip = false;
    };
    std::map<std::int64_t, std::pair<char, int>> bases;
    std::map<std::int64_t, Insertion> insertions_after;
    std::vector<Deletion> deletions;
};

ReadLayout layout_for(const igv::Alignment& alignment) {
    ReadLayout layout;
    auto reference_position = alignment.interval.start;
    std::size_t read_position = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::size_t>(operation.length);
        switch (operation.operation) {
            case 'M': case '=': case 'X':
                for (std::size_t i = 0; i < length && read_position + i < alignment.sequence.size(); ++i) {
                    const auto quality = read_position + i < alignment.qualities.size()
                        ? static_cast<int>(static_cast<unsigned char>(alignment.qualities[read_position + i])) - 33
                        : 0;
                    layout.bases.emplace(reference_position + static_cast<std::int64_t>(i),
                                         std::pair{static_cast<char>(std::toupper(static_cast<unsigned char>(alignment.sequence[read_position + i]))), quality});
                }
                reference_position += static_cast<std::int64_t>(length);
                read_position += length;
                break;
            case 'I':
                if (length > 0 && read_position < alignment.sequence.size() && reference_position > alignment.interval.start) {
                    auto sequence = alignment.sequence.substr(read_position, length);
                    std::transform(sequence.begin(), sequence.end(), sequence.begin(), [](unsigned char c) {
                        return static_cast<char>(std::toupper(c));
                    });
                    std::vector<int> qualities;
                    for (std::size_t i = 0; i < length; ++i) {
                        qualities.push_back(read_position + i < alignment.qualities.size()
                            ? static_cast<int>(static_cast<unsigned char>(alignment.qualities[read_position + i])) - 33
                            : 0);
                    }
                    layout.insertions_after[reference_position - 1] = {std::move(sequence), std::move(qualities)};
                }
                read_position += length;
                break;
            case 'D': case 'N':
                layout.deletions.push_back({{alignment.interval.contig, reference_position,
                                             reference_position + static_cast<std::int64_t>(length)}, operation.operation == 'N'});
                reference_position += static_cast<std::int64_t>(length);
                break;
            case 'S':
                read_position += length;
                break;
            case 'H': case 'P':
                break;
            default:
                break;
        }
    }
    return layout;
}

bool deleted_at(const ReadLayout& layout, const std::int64_t position) {
    return std::any_of(layout.deletions.begin(), layout.deletions.end(), [position](const auto& deletion) {
        return deletion.interval.start <= position && position < deletion.interval.end;
    });
}

std::optional<int> covered_quality(const ReadLayout& layout, const std::int64_t start, const std::size_t length) {
    int minimum_quality = std::numeric_limits<int>::max();
    for (std::size_t i = 0; i < length; ++i) {
        const auto position = start + static_cast<std::int64_t>(i);
        const auto base = layout.bases.find(position);
        if (base == layout.bases.end() || deleted_at(layout, position)) return std::nullopt;
        minimum_quality = std::min(minimum_quality, base->second.second);
    }
    return minimum_quality == std::numeric_limits<int>::max() ? std::optional<int>{} : minimum_quality;
}

// The lowest quality among the first bases of the insertions after these positions.
std::optional<int> insertion_quality(const ReadLayout& layout, const std::int64_t first_anchor, const std::int64_t last_anchor) {
    int minimum_quality = std::numeric_limits<int>::max();
    for (auto insertion = layout.insertions_after.lower_bound(first_anchor);
         insertion != layout.insertions_after.end() && insertion->first <= last_anchor; ++insertion) {
        minimum_quality = std::min(minimum_quality, insertion->second.qualities.front());
    }
    return minimum_quality == std::numeric_limits<int>::max() ? std::optional<int>{} : minimum_quality;
}

std::optional<int> sequence_matches(const ReadLayout& layout, const std::int64_t start, const std::string& sequence) {
    int minimum_quality = 10000;
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        const auto position = start + static_cast<std::int64_t>(i);
        const auto base = layout.bases.find(position);
        if (base == layout.bases.end() || deleted_at(layout, position) || base->second.first != sequence[i]) return std::nullopt;
        minimum_quality = std::min(minimum_quality, base->second.second);
    }
    return minimum_quality == 10000 ? std::optional<int>{} : minimum_quality;
}

struct AlleleCall { Allele allele; int minimum_base_quality; };

// True for a single-base substitution, or when one allele is a prefix of the
// other: the shapes the CIGAR-event logic in call_allele handles directly.
bool anchored_or_single_base(const VariantQuery& query) {
    return (query.reference.size() == 1 && query.alternate.size() == 1)
        || query.reference.starts_with(query.alternate) || query.alternate.starts_with(query.reference);
}

// Whether an insertion may be the expected one: it has the same length, it
// differs only in bases below the quality cutoff, and at least half of its bases pass.
bool insertion_agrees(const ReadLayout::Insertion& insertion, const std::string_view expected, const int minimum_base_quality) {
    if (insertion.sequence.size() != expected.size()) return false;
    std::size_t usable = 0;
    for (std::size_t i = 0; i < expected.size(); ++i) {
        if (insertion.qualities[i] < minimum_base_quality) continue;
        ++usable;
        if (insertion.sequence[i] != expected[i]) return false;
    }
    return usable * 2 >= expected.size();
}

// Calls single-base substitutions and anchored indels from the read's CIGAR events.
// REF and ALT of an indel are judged on the qualities of the same number of
// bases, or low-quality reads would be lost from one allele more often than from
// the other and VAF would shift with the length of the indel: the last shared
// base, and the base that follows it in the read (the first inserted base, the
// base after the deletion, or the next reference base).
AlleleCall call_allele(const igv::Alignment& alignment, const VariantQuery& query) {
    const auto layout = layout_for(alignment);
    if (!layout.bases.contains(query.position) && !deleted_at(layout, query.position)) return {Allele::no_call, 0};
    const auto ref_match = sequence_matches(layout, query.position, query.reference);
    const auto alt_match = sequence_matches(layout, query.position, query.alternate);
    const auto anchor = query.position + static_cast<std::int64_t>(query.reference.size()) - 1;
    const auto anchor_quality = covered_quality(layout, query.position, 1).value_or(0);

    if (query.reference.size() == query.alternate.size()) {
        // An insertion beside the base is another variant: the read still shows this one.
        const auto quality = covered_quality(layout, query.position, query.reference.size());
        if (!quality) return {Allele::other, anchor_quality};
        if (alt_match) return {Allele::alternate, *alt_match};
        if (ref_match) return {Allele::reference, *ref_match};
        return {Allele::other, *quality};
    }
    const auto next_to = [&layout](const std::int64_t shared_base, const std::int64_t next_base) {
        const auto shared_quality = covered_quality(layout, shared_base, 1).value_or(0);
        return std::min(shared_quality, covered_quality(layout, next_base, 1).value_or(shared_quality));
    };
    if (query.alternate.size() > query.reference.size()) {
        const auto insertion = layout.insertions_after.find(anchor);
        const auto expected = query.alternate.substr(query.reference.size());
        // An insertion beside a deletion replaces bases: a delins, not this insertion.
        const bool replaced = deleted_at(layout, anchor + 1);
        if (ref_match && !replaced && insertion != layout.insertions_after.end() && insertion->second.sequence == expected) {
            return {Allele::alternate, std::min(covered_quality(layout, anchor, 1).value_or(0), insertion->second.qualities.front())};
        }
        if (ref_match && !replaced && insertion == layout.insertions_after.end()) {
            // REF support requires aligned bases on both sides of the junction.
            if (!layout.bases.contains(anchor + 1)) return {Allele::no_call, 0};
            return {Allele::reference, next_to(anchor, anchor + 1)};
        }
        auto other_quality = ref_match.value_or(anchor_quality);
        if (insertion != layout.insertions_after.end()) {
            const auto& [bases, qualities] = insertion->second;
            other_quality = std::min(other_quality, qualities.front());
            if (bases.size() == expected.size()) {
                // Low-quality bases alone cannot tell this insertion from ALT.
                int difference = 0;
                for (std::size_t i = 0; i < bases.size(); ++i) {
                    if (bases[i] != expected[i]) difference = std::max(difference, qualities[i]);
                }
                if (bases != expected) other_quality = std::min(other_quality, difference);
            }
        }
        return {Allele::other, other_quality};
    }
    const auto deletion_start = query.position + static_cast<std::int64_t>(query.alternate.size());
    const auto deletion_end = query.position + static_cast<std::int64_t>(query.reference.size());
    const bool has_expected_deletion = std::any_of(layout.deletions.begin(), layout.deletions.end(), [&](const auto& deletion) {
        return !deletion.reference_skip && deletion.interval.start == deletion_start && deletion.interval.end == deletion_end;
    });
    const auto prefix = sequence_matches(layout, query.position, query.alternate);
    const auto inserted_quality = insertion_quality(layout, query.position, deletion_end - 1);
    if (prefix && has_expected_deletion && !inserted_quality) {
        return {Allele::alternate, next_to(deletion_start - 1, deletion_end)};
    }
    if (ref_match && !inserted_quality) return {Allele::reference, next_to(deletion_start - 1, deletion_start)};
    auto other_quality = ref_match.value_or(prefix.value_or(anchor_quality));
    if (inserted_quality) other_quality = std::min(other_quality, *inserted_quality);
    return {Allele::other, other_quality};
}

bool include_alignment(const igv::Alignment& alignment, const FilterSettings& filters) {
    if ((alignment.flags & (flag_unmapped | flag_qc_fail)) != 0) return false;
    if (!filters.include_duplicates && (alignment.flags & flag_duplicate) != 0) return false;
    if (!filters.include_secondary && (alignment.flags & flag_secondary) != 0) return false;
    if (!filters.include_supplementary && (alignment.flags & flag_supplementary) != 0) return false;
    return alignment.mapping_quality >= filters.minimum_mapping_quality;
}

BaseCountWindow empty_count_window(const std::string& contig, const std::int64_t start, const std::int64_t end) {
    BaseCountWindow window;
    window.contig = contig;
    window.start = start;
    window.end = end;
    const auto width = static_cast<std::size_t>(end - start);
    for (auto* column : {&window.a, &window.c, &window.g, &window.t, &window.n, &window.reference_matches,
                         &window.deletions, &window.insertions, &window.low_quality}) {
        column->assign(width, 0);
    }
    return window;
}

int base_quality_at(const igv::Alignment& alignment, const std::size_t read_position) {
    return read_position < alignment.qualities.size()
        ? static_cast<int>(static_cast<unsigned char>(alignment.qualities[read_position])) - 33
        : 0;
}

// Anchored insertions (ALT = REF + inserted bases) and deletions (REF = ALT +
// deleted bases) are also checked by sequence. Aligners put a long indel in
// the CIGAR only when both flanks are long; otherwise they soft-clip the read
// where it stops matching the reference, so most ALT reads carry the indel as
// a clip at either edge of the alignment, and the CIGAR alone calls them REF,
// OTHER or no-call. Each read, clipped bases included, is compared with two
// local haplotypes: the reference around the indel and the same stretch with
// the indel applied. The read is placed as aligned, or shifted by the indel
// length (where an aligner puts a read that it anchored past the indel), and
// fitted to each haplotype. Without a reference FASTA the reference haplotype
// is the majority of the reads' aligned bases; soft-clipped bases never vote,
// nor do the bases of a read that writes its matches as SEQ '=': those that it
// spells out are its mismatches.
// A delins or a substitution of several bases is fitted only where the read
// does not align on both sides of it (see call_complex_allele).
struct LocalHaplotypes {
    std::int64_t window_start{};  // Reference position of reference[0].
    std::string reference;        // 'N' where no read covers the position.
    std::string alternate;        // reference with the variant applied.
    std::int64_t anchor_index{};  // Index of the anchor (last shared base) in both.
    std::int64_t inserted{};      // Number of bases that ALT is longer (0 for a deletion).
    std::int64_t deleted{};       // Number of bases that ALT is shorter (0 for an insertion).
    int minimum_base_quality{};
    // The reference with each other insertion or deletion that the reads carry.
    // Neighboring duplications, say, can differ from each other by a single base,
    // so a read of one fits the other far better than REF.
    // `commoner` tells whether more reads spell it out than ALT.
    // `as_common` tells whether at least as many do. Reads that fit both do not count.
    // Its own bases are the `length` ones from `start`. `contexts` are the same with
    // each of the sample's contexts below (see place_rivals).
    struct Placed { std::string bases; std::int64_t net{}; };
    struct Rival {
        std::string bases;
        std::int64_t net{};
        bool commoner = false;
        bool as_common = false;
        std::int64_t start{};
        std::int64_t length{};
        std::vector<Placed> contexts{};
    };
    std::vector<Rival> rivals;
    // For a delins or a substitution of several bases: other alleles that change the
    // length as much and that at least as many reads spell out.
    std::vector<std::string> rival_alleles;
    // Other sequences that the sample shows around the variant, each with REF and
    // with ALT: with a nearby insertion or deletion, or with an intron spliced out
    // or retained. A read of either allele may come from any of them.
    // `net` is the change in length, and `moved` how far it moves the variant. An
    // insertion or deletion replaces the reference bases from `start` to `end`.
    struct Context { std::string reference, alternate; std::int64_t net{}; std::int64_t moved{}; std::int64_t start{}; std::int64_t end{}; };
    std::vector<Context> contexts;

    std::int64_t change() const { return inserted - deleted; }
};

// The reference bases deleted by each D operation, from the MD tag ("10^AC5").
// Empty when the tag is absent or does not match the CIGAR.
std::vector<std::string> deleted_bases(const igv::Alignment& alignment) {
    const auto tag = std::find_if(alignment.tags.begin(), alignment.tags.end(), [](const auto& item) { return item.name == "MD"; });
    if (tag == alignment.tags.end()) return {};
    std::vector<std::string> runs;
    bool deleted = false;
    for (const char character : tag->value) {
        if (character == '^') {
            runs.emplace_back();
            deleted = true;
        } else if (!std::isalpha(static_cast<unsigned char>(character))) {
            deleted = false;
        } else if (deleted) {
            runs.back() += static_cast<char>(std::toupper(static_cast<unsigned char>(character)));
        }
    }
    std::size_t next = 0;
    for (const auto& operation : alignment.cigar) {
        if (operation.operation != 'D') continue;
        if (next == runs.size() || runs[next].size() != static_cast<std::size_t>(operation.length)) return {};
        ++next;
    }
    return next == runs.size() ? runs : std::vector<std::string>{};
}

// Whether two sequences are the same as far as both are known.
bool agree(const std::string_view left, const std::string_view right) {
    return std::equal(left.begin(), left.end(), right.begin(), right.end(),
                      [](const char a, const char b) { return a == b || a == 'N' || b == 'N'; });
}

// The read's bases [first, last), and the same with unknown (N) where the
// quality is below the cutoff.
struct ReadBases { std::string raw, known; };
ReadBases read_bases(const igv::Alignment& alignment, const std::int64_t first, const std::int64_t last, const int minimum_base_quality) {
    ReadBases bases;
    for (auto index = static_cast<std::size_t>(first); index < static_cast<std::size_t>(last); ++index) {
        const auto base = static_cast<char>(std::toupper(static_cast<unsigned char>(alignment.sequence[index])));
        bases.raw += base == 'A' || base == 'C' || base == 'G' || base == 'T' ? base : 'N';
        bases.known += base_quality_at(alignment, index) >= minimum_base_quality ? bases.raw.back() : 'N';
    }
    return bases;
}

bool half_known(const std::string& bases) {
    return std::count(bases.begin(), bases.end(), 'N') * 2 <= std::ssize(bases);
}

// Whether at least half of the bases that the read shows are known. A clipped
// read may end within an insertion.
bool half_known(const ReadBases& bases) {
    const auto missing = std::count(bases.raw.begin(), bases.raw.end(), 'N');
    return (bases.raw.empty() || missing < std::ssize(bases.raw))
        && (std::count(bases.known.begin(), bases.known.end(), 'N') - missing) * 2 <= std::ssize(bases.raw) - missing;
}

// Bases that `count` reads place `offset` bases from the start of ALT's own.
struct SpelledBases { std::int64_t offset{}; ReadBases bases; std::int64_t count{}; };

// ALT's own bases as the reads that agree with it spell them. A base that is
// low-quality in every read is ALT's only if more than half of them still show
// it; otherwise it is another base that they show. An allele that no read shows is then not
// taken from reads that merely cannot rule it out.
std::string spelled_alternate(std::string alternate, const std::vector<SpelledBases>& reads) {
    constexpr std::string_view letters = "ACGT";
    std::vector<std::array<std::int64_t, 4>> shown(alternate.size());
    std::vector<bool> confirmed(alternate.size());
    for (const auto& read : reads) {
        for (std::size_t i = 0; i < read.bases.raw.size(); ++i) {
            const auto position = read.offset + static_cast<std::int64_t>(i);
            if (position < 0 || position >= std::ssize(alternate)) continue;
            const auto slot = static_cast<std::size_t>(position);
            if (read.bases.known[i] != 'N') confirmed[slot] = true;
            else if (const auto letter = letters.find(read.bases.raw[i]); letter != std::string_view::npos) shown[slot][letter] += read.count;
        }
    }
    for (std::size_t slot = 0; slot < alternate.size(); ++slot) {
        if (confirmed[slot]) continue;
        const auto own = letters.find(alternate[slot]);
        const auto total = std::accumulate(shown[slot].begin(), shown[slot].end(), std::int64_t{});
        const auto own_count = own == std::string_view::npos ? 0 : shown[slot][own];
        if (total == 0 || own_count * 2 > total) continue;
        if (own != std::string_view::npos) shown[slot][own] = 0;
        const auto other = std::max_element(shown[slot].begin(), shown[slot].end());
        alternate[slot] = letters[static_cast<std::size_t>(other - shown[slot].begin())];
    }
    return alternate;
}

// An insertion or deletion in a read, and the read's bases there. An insertion
// beside a deletion is one event: neither is ALT by itself. A repeat lets the
// aligner put an insertion elsewhere than the query does, so the bases of one
// as long as the query's reach from the one place to the other, unless another
// gap lies between. Of those outside the insertion, a base that differs from the
// reference is a nearby variant and does not count, except to make up ALT.
struct IndelEvent {
    std::int64_t start{};  // Of the bases in the local reference with the event applied.
    std::int64_t net{};    // Change in length.
    ReadBases bases;

    std::int64_t end() const { return start + std::ssize(bases.raw); }
    std::string applied(const std::string& reference) const {
        return reference.substr(0, static_cast<std::size_t>(start)) + bases.known + reference.substr(static_cast<std::size_t>(end() - net));
    }
    bool agrees(const std::string& haplotype) const {
        return agree(bases.known, std::string_view(haplotype).substr(static_cast<std::size_t>(start), bases.known.size()));
    }
    auto key() const { return std::tie(start, net, bases.known, bases.raw); }
    bool operator<(const IndelEvent& other) const { return key() < other.key(); }
};

// Reads that agree on one event, or an allele that they are compared with.
struct CountedEvent {
    IndelEvent event;
    std::int64_t count{};
    std::string haplotype;

    bool same(const CountedEvent& other) const {
        if (event.net != other.event.net) return false;
        const auto first = static_cast<std::size_t>(std::min(event.start, other.event.start));
        const auto length = static_cast<std::size_t>(std::max(event.end(), other.event.end())) - first;
        return agree(std::string_view(haplotype).substr(first, length), std::string_view(other.haplotype).substr(first, length));
    }
};

// The read's insertions and deletions, of any size: next to a duplication, even
// a read with one inserted base can fit ALT better than REF by chance.
std::vector<IndelEvent> indel_events(const igv::Alignment& alignment, const LocalHaplotypes& haplotypes) {
    const auto width = static_cast<std::int64_t>(haplotypes.reference.size());
    const auto read_length = static_cast<std::int64_t>(alignment.sequence.size());
    auto reference_position = alignment.interval.start;
    std::int64_t read_position = 0;
    struct Gap { std::int64_t position{}, deleted{}, read_index{}, inserted{}; };
    std::vector<Gap> gaps;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        const char kind = operation.operation;
        if (kind == 'D' || (kind == 'I' && reference_position > alignment.interval.start)) {
            if (gaps.empty() || gaps.back().position + gaps.back().deleted != reference_position
                || gaps.back().read_index + gaps.back().inserted != read_position) {
                gaps.push_back({reference_position, 0, read_position, 0});
            }
            (kind == 'D' ? gaps.back().deleted : gaps.back().inserted) += length;
        }
        if (kind == 'M' || kind == '=' || kind == 'X' || kind == 'D' || kind == 'N') reference_position += length;
        if (kind == 'M' || kind == '=' || kind == 'X' || kind == 'I' || kind == 'S') read_position += length;
    }
    std::vector<IndelEvent> events;
    for (const auto& gap : gaps) {
        const auto index = gap.position - haplotypes.window_start;
        if (index <= 0 || index >= width - gap.deleted
            || gap.read_index + gap.inserted > read_length) continue;
        const auto net = gap.inserted - gap.deleted;
        const auto offset = index - gap.read_index;
        const auto place = haplotypes.anchor_index + 1;
        auto first = index;
        auto last = index + gap.inserted;
        if (net == haplotypes.inserted && std::none_of(gaps.begin(), gaps.end(), [&](const Gap& other) {
                const auto at = other.position - haplotypes.window_start;
                return at != index && at <= std::max(index, place) && at + other.deleted >= std::min(index, place);
            })) {
            first = std::max(offset, std::min(first, place));
            last = std::min(offset + read_length, std::max(last, place + net));
        }
        IndelEvent event{first, net, read_bases(alignment, first - offset, last - offset, haplotypes.minimum_base_quality)};
        if (net == haplotypes.inserted && !event.agrees(haplotypes.alternate)) {
            for (auto position = first; position < last; ++position) {
                if (position >= index && position < index + gap.inserted) continue;
                auto& base = event.bases.known[static_cast<std::size_t>(position - first)];
                const auto usual = haplotypes.reference[static_cast<std::size_t>(position < index ? position : position - net)];
                if (base != 'N' && usual != 'N') base = usual;
            }
        }
        events.push_back(std::move(event));
    }
    return events;
}

enum class HaplotypeFit { alternate, reference, rival, tie, poor };
struct HaplotypeVerdict {
    HaplotypeFit fit = HaplotypeFit::tie;
    int minimum_base_quality{};
    std::int64_t offset{};      // Index in the haplotype of the allele that fits of the read's first base.
    std::int64_t mismatches{};  // With that haplotype.
};

HaplotypeVerdict fit_indel_haplotypes(const igv::Alignment& alignment, const LocalHaplotypes& haplotypes, bool near = true);

// The insertion of a read that fits ALT but whose own alignment does not show
// it, mostly because it is clipped there. Bases beyond the read's end are N.
std::optional<IndelEvent> fitted_insertion(const igv::Alignment& alignment, const LocalHaplotypes& haplotypes) {
    if (haplotypes.inserted == 0) return std::nullopt;
    // Most reads align straight through the site and need no fit. A read of a
    // duplication aligns through the first copy, and is clipped only after it.
    constexpr std::int64_t margin = 25;
    const auto anchor = haplotypes.window_start + haplotypes.anchor_index;
    const auto site_end = anchor + haplotypes.inserted + margin;
    auto position = alignment.interval.start;
    auto block_start = position;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        const char kind = operation.operation;
        const bool aligned = kind == 'M' || kind == '=' || kind == 'X';
        if (aligned || kind == 'D' || kind == 'N') position += length;
        if (aligned && block_start <= anchor - margin && position > site_end) return std::nullopt;
        if (kind == 'I' || kind == 'D' || kind == 'N') block_start = position;
    }
    const auto verdict = fit_indel_haplotypes(alignment, haplotypes);
    if (verdict.fit != HaplotypeFit::alternate) return std::nullopt;
    const auto start = haplotypes.anchor_index + 1;
    const auto end = start + haplotypes.inserted;
    const auto first = std::clamp(verdict.offset, start, end);
    const auto last = std::clamp(verdict.offset + std::ssize(alignment.sequence), first, end);
    auto bases = read_bases(alignment, first - verdict.offset, last - verdict.offset, haplotypes.minimum_base_quality);
    for (auto* text : {&bases.known, &bases.raw}) {
        text->insert(0, static_cast<std::size_t>(first - start), 'N');
        text->append(static_cast<std::size_t>(end - last), 'N');
    }
    return IndelEvent{start, haplotypes.inserted, std::move(bases)};
}

// Adds a context for each insertion or deletion near the variant that enough
// reads carry not to be an error. One at the place of a queried insertion or
// deletion is another allele of it instead (see add_rivals). Aligners write a
// delins as mismatches and an indel: that indel is part of ALT, not a neighbor.
void add_neighbors(LocalHaplotypes& haplotypes, const std::vector<igv::Alignment>& alignments, const FilterSettings& filters,
                   const std::int64_t reference_start, const std::int64_t reference_end, const bool anchored) {
    std::map<IndelEvent, std::int64_t> counts;
    for (const auto& alignment : alignments) {
        if (!include_alignment(alignment, filters)) continue;
        for (auto& event : indel_events(alignment, haplotypes)) ++counts[std::move(event)];
    }
    const auto covering = [&](const std::int64_t index) {
        const auto position = haplotypes.window_start + index;
        return std::count_if(alignments.begin(), alignments.end(), [&](const auto& alignment) {
            return include_alignment(alignment, filters) && alignment.interval.start < position && alignment.interval.end > position;
        });
    };
    std::vector<std::pair<IndelEvent, std::int64_t>> neighbors;
    for (const auto& [event, count] : counts) {
        if (event.bases.known.find('N') != std::string::npos) continue;
        if (count >= 3 && count * 20 >= covering(event.start)) neighbors.emplace_back(event, count);
    }
    std::stable_sort(neighbors.begin(), neighbors.end(), [](const auto& left, const auto& right) { return left.second > right.second; });
    // Only a neighbor within the compared bases can disturb the comparison.
    constexpr std::int64_t distance = 60;
    constexpr std::size_t maximum_contexts = 4;
    const auto replaced = std::min(reference_end - reference_start, reference_end - reference_start + haplotypes.change());
    for (const auto& [event, count] : neighbors) {
        (void)count;
        if (haplotypes.contexts.size() == maximum_contexts) break;
        const auto event_end = event.end() - event.net;  // In the reference.
        const bool before = event_end <= reference_start && event_end >= reference_start - distance;
        const bool after = event.start >= reference_end + (anchored ? 1 : 0) && event.start <= reference_end + distance;
        if (!before && !after) continue;
        auto applied = event.applied(haplotypes.reference);
        // REF with the delins' own indel differs from ALT only in the replaced bases.
        if (!anchored && event.net == haplotypes.change()
            && std::inner_product(applied.begin(), applied.end(), haplotypes.alternate.begin(), std::int64_t{0}, std::plus<>(),
                                  [](const char left, const char right) { return left != right && left != 'N' && right != 'N'; }) <= replaced) continue;
        auto moved = event;
        if (after) moved.start += haplotypes.change();
        haplotypes.contexts.push_back({std::move(applied), moved.applied(haplotypes.alternate),
                                       event.net, before ? event.net : 0, event.start, event_end});
    }
}

// Adds the other indels that the reads carry. Those much
// rarer than the commonest one may be errors. ALT and a rival are compared by
// the reads that tell them apart: one that is low-quality where they differ
// supports neither.
void add_rivals(LocalHaplotypes& haplotypes, const std::vector<igv::Alignment>& alignments, const FilterSettings& filters) {
    std::map<IndelEvent, std::int64_t> counts;
    for (const auto& alignment : alignments) {
        if (!include_alignment(alignment, filters)) continue;
        auto events = indel_events(alignment, haplotypes);
        for (auto& event : events) ++counts[std::move(event)];
        if (!events.empty()) continue;
        if (auto event = fitted_insertion(alignment, haplotypes)) ++counts[std::move(*event)];
    }
    // Take events with the best known bases first, so that they stand for the others.
    std::vector<std::pair<IndelEvent, std::int64_t>> ordered(counts.begin(), counts.end());
    std::stable_sort(ordered.begin(), ordered.end(), [](const auto& left, const auto& right) {
        const auto unknown = [](const std::string& bases) { return std::count(bases.begin(), bases.end(), 'N'); };
        return unknown(left.first.bases.known) < unknown(right.first.bases.known);
    });
    const auto net = haplotypes.inserted - haplotypes.deleted;
    std::vector<CountedEvent> alternates;
    std::vector<CountedEvent> others;
    std::vector<SpelledBases> spelled;
    std::int64_t alternate_total = 0;
    for (const auto& [event, count] : ordered) {
        CountedEvent counted{event, count, event.applied(haplotypes.reference)};
        if (event.net == net && agree(counted.haplotype, haplotypes.alternate)) {
            spelled.push_back({event.start - haplotypes.anchor_index - 1, event.bases, count});
            alternates.push_back(std::move(counted));
            alternate_total += count;
            continue;
        }
        if (!half_known(event.bases)) continue;
        const auto known = std::find_if(others.begin(), others.end(), [&counted](const auto& other) { return other.same(counted); });
        if (known == others.end()) others.push_back(std::move(counted));
        else known->count += count;
    }
    std::int64_t commonest = 0;
    for (const auto& other : others) commonest = std::max(commonest, other.count);
    for (const auto& other : others) {
        std::int64_t alternate_count = 0;
        for (const auto& alternate : alternates) {
            if (alternate_count > other.count) break;
            if (!alternate.same(other)) alternate_count += alternate.count;
        }
        // Many reads of ALT may be too poor to tell it from a rival that is as common.
        const bool as_common = other.count >= alternate_count;
        // A single read that differs from better known ALT bases is ALT with an error.
        if (!as_common && other.count == 1 && other.event.net == haplotypes.inserted) continue;
        if (other.count * 10 >= std::max(commonest, as_common ? std::int64_t{0} : alternate_total)) {
            auto haplotype = other.haplotype;
            // What the reads do not show of an insertion at ALT's own place is taken from ALT.
            if (other.event.net == haplotypes.inserted && other.event.start == haplotypes.anchor_index + 1) {
                for (auto index = other.event.start; index < other.event.end(); ++index) {
                    auto& base = haplotype[static_cast<std::size_t>(index)];
                    if (base == 'N') base = haplotypes.alternate[static_cast<std::size_t>(index)];
                }
            }
            haplotypes.rivals.push_back({std::move(haplotype), other.event.net, other.count > alternate_count, as_common,
                                         other.event.start, std::ssize(other.event.bases.raw)});
        }
    }
    if (haplotypes.inserted == 0) return;
    const auto start = static_cast<std::size_t>(haplotypes.anchor_index + 1);
    const auto length = static_cast<std::size_t>(haplotypes.inserted);
    const auto own = haplotypes.alternate.substr(start, length);
    if (const auto shown = spelled_alternate(own, spelled); shown != own) {
        auto haplotype = haplotypes.alternate;
        haplotypes.rivals.push_back({haplotype.replace(start, length, shown), net, true, true,
                                     static_cast<std::int64_t>(start), haplotypes.inserted});
    }
}

AlleleCall call_complex_allele(
    const igv::Alignment& alignment, const VariantQuery& query, const LocalHaplotypes& haplotypes, ReadBases* observed = nullptr);

// Fills rival_alleles, and the rivals made of them. Not every base of ALT needs a good
// quality, so a read of a similar allele could otherwise pass for ALT where they
// differ. As in add_rivals, only reads that tell the two apart are compared.
void add_rival_alleles(LocalHaplotypes& haplotypes, const VariantQuery& query,
                       const std::vector<igv::Alignment>& alignments, const FilterSettings& filters) {
    std::map<std::tuple<std::ptrdiff_t, std::string, std::string>, std::int64_t> alleles;  // By number of unknown bases.
    for (const auto& alignment : alignments) {
        if (!include_alignment(alignment, filters)) continue;
        ReadBases bases;
        (void)call_complex_allele(alignment, query, haplotypes, &bases);
        if (!bases.raw.empty()) ++alleles[{std::count(bases.known.begin(), bases.known.end(), 'N'), bases.known, bases.raw}];
    }
    std::vector<SpelledBases> alternates;
    std::vector<std::pair<std::string, std::int64_t>> others;
    for (const auto& [allele, count] : alleles) {
        const auto& [unknown, bases, raw] = allele;
        if (agree(bases, query.alternate)) {
            alternates.push_back({0, {raw, bases}, count});
            continue;
        }
        if (!half_known(bases) || agree(bases, query.reference)) continue;
        const auto known = std::find_if(others.begin(), others.end(), [&bases](const auto& other) { return agree(other.first, bases); });
        if (known == others.end()) others.emplace_back(bases, count);
        else known->second += count;
    }
    for (const auto& [bases, count] : others) {
        std::int64_t alternate_count = 0;
        for (const auto& alternate : alternates) {
            if (alternate_count > count) break;
            if (!agree(alternate.bases.known, bases)) alternate_count += alternate.count;
        }
        if (count >= alternate_count) haplotypes.rival_alleles.push_back(bases);
    }
    if (auto shown = spelled_alternate(query.alternate, alternates); shown != query.alternate) haplotypes.rival_alleles.push_back(std::move(shown));
    const auto first = query.position - haplotypes.window_start;
    for (const auto& allele : haplotypes.rival_alleles) {
        auto bases = haplotypes.reference;
        bases.replace(static_cast<std::size_t>(first), query.reference.size(), allele);
        haplotypes.rivals.push_back({std::move(bases), haplotypes.change(), true, true, first, std::ssize(allele)});
    }
}

// Applies each rival to the sample's contexts too. REF and ALT are compared with and
// without a nearby insertion or deletion, so a read that carries a rival and that
// nearby one would otherwise fit ALT best, which differs from it by less. A rival
// and a nearby change that make up ALT together are ALT, as an aligner may split it.
void place_rivals(LocalHaplotypes& haplotypes) {
    for (auto& rival : haplotypes.rivals) {
        const auto end = rival.start + rival.length - rival.net;  // In the reference.
        for (const auto& context : haplotypes.contexts) {
            if (context.net != 0 && context.start <= end && context.end >= rival.start) continue;
            const auto moved = context.net != 0 && context.end <= rival.start ? context.net : 0;
            auto bases = context.reference;
            bases.replace(static_cast<std::size_t>(rival.start + moved), static_cast<std::size_t>(rival.length - rival.net),
                          rival.bases, static_cast<std::size_t>(rival.start), static_cast<std::size_t>(rival.length));
            if (agree(bases, haplotypes.alternate) || std::any_of(haplotypes.contexts.begin(), haplotypes.contexts.end(),
                    [&bases](const auto& other) { return agree(bases, other.alternate); })) continue;
            rival.contexts.push_back({std::move(bases), context.net});
        }
    }
}

// How many reads show A, C, G and T at each reference position from `start` on.
// Soft-clipped bases never vote, nor do low-quality ones.
using BaseVotes = std::vector<std::array<int, 4>>;
BaseVotes reference_votes(const std::vector<igv::Alignment>& alignments, const FilterSettings& filters,
                          const std::int64_t start, const std::size_t width) {
    BaseVotes votes(width, std::array<int, 4>{});
    const auto end = start + static_cast<std::int64_t>(width);
    const int minimum_vote_quality = std::max(10, filters.minimum_base_quality);
    const auto vote = [&votes](const std::size_t slot, const char base) {
        switch (std::toupper(static_cast<unsigned char>(base))) {
            case 'A': ++votes[slot][0]; break;
            case 'C': ++votes[slot][1]; break;
            case 'G': ++votes[slot][2]; break;
            case 'T': ++votes[slot][3]; break;
            default: break;
        }
    };
    for (const auto& alignment : alignments) {
        if (!include_alignment(alignment, filters)) continue;
        const bool spelled_out = alignment.sequence.find('=') == std::string::npos;
        const auto deleted = deleted_bases(alignment);
        std::size_t next_deleted = 0;
        auto reference_position = alignment.interval.start;
        std::size_t read_position = 0;
        for (const auto& operation : alignment.cigar) {
            const auto length = static_cast<std::size_t>(operation.length);
            switch (operation.operation) {
                case 'M': case '=': case 'X':
                    for (std::size_t i = 0; spelled_out && i < length && read_position + i < alignment.sequence.size(); ++i) {
                        const auto position = reference_position + static_cast<std::int64_t>(i);
                        if (position < start || position >= end) continue;
                        if (base_quality_at(alignment, read_position + i) < minimum_vote_quality) continue;
                        vote(static_cast<std::size_t>(position - start), alignment.sequence[read_position + i]);
                    }
                    reference_position += static_cast<std::int64_t>(length);
                    read_position += length;
                    break;
                case 'I': case 'S':
                    read_position += length;
                    break;
                case 'D':
                    // When most reads carry a deletion, the bases it removes are known from them.
                    if (next_deleted < deleted.size()) {
                        const auto& bases = deleted[next_deleted++];
                        for (std::size_t i = 0; i < bases.size(); ++i) {
                            const auto position = reference_position + static_cast<std::int64_t>(i);
                            if (position < start || position >= end) continue;
                            vote(static_cast<std::size_t>(position - start), bases[i]);
                        }
                    }
                    reference_position += static_cast<std::int64_t>(length);
                    break;
                case 'N':
                    reference_position += static_cast<std::int64_t>(length);
                    break;
                default:
                    break;
            }
        }
    }
    return votes;
}

// The commonest base at each of these positions, or N where no read shows one.
std::string commonest_bases(const std::vector<igv::Alignment>& alignments, const FilterSettings& filters,
                            const std::int64_t start, const std::size_t width) {
    const auto votes = reference_votes(alignments, filters, start, width);
    std::string bases(width, 'N');
    for (std::size_t slot = 0; slot < width; ++slot) {
        const auto best = std::max_element(votes[slot].begin(), votes[slot].end());
        if (*best > 0) bases[slot] = "ACGT"[best - votes[slot].begin()];
    }
    return bases;
}

// The same insertion or deletion at the leftmost position that the reads' bases
// allow, or nothing if that is where it is. A repeat lets one indel be written at
// several positions, and a long duplication written at its right end is mostly
// clipped out of the reads near that position: they show it at its left end.
// The bases where most reads disagree with REF are left alone, and so is an
// indel beside an intron, whose other side is not next to it in the genome.
// The last base that REF and ALT share is not put on a nearby SNP.
std::optional<VariantQuery> leftmost_spelling(
    const VariantQuery& query, const std::vector<igv::Alignment>& alignments, const FilterSettings& filters) {
    const bool insertion = query.alternate.size() > query.reference.size();
    const auto& shorter = insertion ? query.reference : query.alternate;
    const auto& longer = insertion ? query.alternate : query.reference;
    if (shorter.size() != 1 || longer.size() < 2 || longer.front() != shorter.front()) return std::nullopt;
    constexpr std::int64_t reach = 400;
    auto limit = std::max<std::int64_t>(0, query.position - reach);
    const auto start = limit;
    const auto votes = reference_votes(alignments, filters, start,
        static_cast<std::size_t>(query.position - start) + query.reference.size());
    for (const auto& alignment : alignments) {
        if (!include_alignment(alignment, filters)) continue;
        auto position = alignment.interval.start;
        for (const auto& operation : alignment.cigar) {
            const auto kind = operation.operation;
            if (kind != 'M' && kind != '=' && kind != 'X' && kind != 'D' && kind != 'N') continue;
            position += static_cast<std::int64_t>(operation.length);
            if (kind == 'N' && position <= query.position) limit = std::max(limit, position);
        }
    }
    // The commonest base, or N without votes, and whether at least 80% show it.
    const auto shown = [&](const std::int64_t position) {
        const auto& count = votes[static_cast<std::size_t>(position - start)];
        const auto best = std::max_element(count.begin(), count.end());
        const auto total = std::accumulate(count.begin(), count.end(), 0);
        return std::pair{*best > 0 ? "ACGT"[best - count.begin()] : 'N', *best > 0 && *best * 5 >= total * 4};
    };
    if (const auto base = shown(query.position).first; base != 'N' && base != shorter.front()) return std::nullopt;
    auto unit = longer.substr(1);
    auto anchor = shorter.front();
    auto position = query.position;
    std::optional<VariantQuery> leftmost;
    while (position > limit && anchor == unit.back()) {
        const auto [base, clear] = shown(position - 1);
        if (base == 'N') break;
        unit.pop_back();
        unit.insert(unit.begin(), anchor);
        anchor = base;
        --position;
        if (!clear) continue;
        leftmost = query;
        leftmost->position = position;
        (insertion ? leftmost->reference : leftmost->alternate) = std::string(1, anchor);
        (insertion ? leftmost->alternate : leftmost->reference) = anchor + unit;
    }
    return leftmost;
}

// Cuts sequencing adapter from the clipped ends of reads. Where a fragment is
// shorter than its two reads, each runs through it into adapter, and a few such
// bases can fit ALT by chance. The start of the forward read is then the end of
// the reverse one, which gives the length of the fragment whatever the adapter.
void trim_adapters(std::vector<igv::Alignment>& alignments) {
    const auto clip = [](const igv::Alignment& alignment, const bool leading) -> std::int64_t {
        if (alignment.cigar.size() < 2) return 0;
        const auto& operation = leading ? alignment.cigar.front() : alignment.cigar.back();
        return operation.operation == 'S' ? static_cast<std::int64_t>(operation.length) : 0;
    };
    std::map<std::string_view, std::array<igv::Alignment*, 2>> pairs;
    for (auto& alignment : alignments) {
        if ((alignment.flags & flag_paired) == 0 || (alignment.flags & (flag_unmapped | flag_secondary | flag_supplementary)) != 0
            || alignment.name.empty() || alignment.name == "*" || alignment.sequence.find('=') != std::string::npos) continue;
        const bool reverse = (alignment.flags & flag_reverse) != 0;
        if (clip(alignment, reverse) > 0) pairs[alignment.name][reverse ? 1 : 0] = &alignment;
    }
    // Shorter overlaps can be chance or a repeat.
    constexpr std::int64_t minimum_fragment = 20;
    // The first adapter bases may match the reference and be aligned.
    constexpr std::int64_t slack = 5;
    for (auto& [name, pair] : pairs) {
        (void)name;
        const auto [forward, reverse] = pair;
        if (!forward || !reverse) continue;
        const std::int64_t forward_length = std::ssize(forward->sequence);
        const std::int64_t reverse_length = std::ssize(reverse->sequence);
        const auto forward_clip = clip(*forward, false);
        const auto reverse_clip = clip(*reverse, true);
        const auto shortest = std::max({minimum_fragment, forward_length - forward_clip - slack, reverse_length - reverse_clip - slack});
        for (auto length = std::min(forward_length, reverse_length); length >= shortest; --length) {
            std::int64_t mismatches = 0;
            for (std::int64_t i = 0; i < length && mismatches * 10 <= length; ++i) {
                mismatches += std::toupper(static_cast<unsigned char>(forward->sequence[static_cast<std::size_t>(i)]))
                    != std::toupper(static_cast<unsigned char>(reverse->sequence[static_cast<std::size_t>(reverse_length - length + i)]));
            }
            if (mismatches * 10 > length) continue;
            const auto cut = [](igv::Alignment& alignment, const std::int64_t count, const bool leading) {
                if (count <= 0) return;
                const auto size = static_cast<std::size_t>(count);
                auto& operation = leading ? alignment.cigar.front() : alignment.cigar.back();
                operation.length -= static_cast<decltype(operation.length)>(count);
                const auto trim = [&](std::string& text) {
                    if (text.size() >= size) text.erase(leading ? 0 : text.size() - size, size);
                };
                trim(alignment.sequence);
                trim(alignment.qualities);
                if (operation.length == 0) alignment.cigar.erase(leading ? alignment.cigar.begin() : std::prev(alignment.cigar.end()));
            };
            cut(*forward, std::min(forward_clip, forward_length - length), false);
            cut(*reverse, std::min(reverse_clip, reverse_length - length), true);
            break;
        }
    }
}

// A variant as it is counted, and the reads near it.
struct PlacedVariant {
    VariantQuery query;
    std::vector<igv::Alignment> alignments;
};

PlacedVariant place_variant(const igv::AlignmentReader& reader, VariantQuery query, const FilterSettings& filters) {
    PlacedVariant placed{std::move(query), {}};
    placed.alignments = reader.get(placed.query.query_window());
    trim_adapters(placed.alignments);
    // The reads at the new position may show that the repeat goes on.
    constexpr int maximum_moves = 10;
    for (int move = 0; move < maximum_moves; ++move) {
        auto leftmost = leftmost_spelling(placed.query, placed.alignments, filters);
        if (!leftmost) break;
        placed.query = std::move(*leftmost);
        placed.alignments = reader.get(placed.query.query_window());
        trim_adapters(placed.alignments);
    }
    return placed;
}

std::optional<LocalHaplotypes> local_haplotypes(const VariantQuery& query, const std::vector<igv::Alignment>& alignments,
                                               const FilterSettings& filters) {
    if (query.reference.size() == 1 && query.alternate.size() == 1) return std::nullopt;
    const bool anchored = anchored_or_single_base(query);
    constexpr std::int64_t flank = 400;
    const auto shared = std::min(query.reference.size(), query.alternate.size());
    const auto anchor = query.position + static_cast<std::int64_t>(shared) - 1;
    LocalHaplotypes haplotypes;
    haplotypes.minimum_base_quality = filters.minimum_base_quality;
    haplotypes.window_start = std::max<std::int64_t>(0, query.position - flank);
    const auto window_end = query.position + static_cast<std::int64_t>(query.reference.size()) + flank;
    const auto width = static_cast<std::size_t>(window_end - haplotypes.window_start);
    haplotypes.reference = commonest_bases(alignments, filters, haplotypes.window_start, width);
    // The query defines REF, whatever the reads say there.
    for (std::size_t i = 0; i < query.reference.size(); ++i) {
        const auto position = query.position + static_cast<std::int64_t>(i);
        if (position >= haplotypes.window_start) {
            haplotypes.reference[static_cast<std::size_t>(position - haplotypes.window_start)] =
                static_cast<char>(std::toupper(static_cast<unsigned char>(query.reference[i])));
        }
    }
    haplotypes.anchor_index = anchor - haplotypes.window_start;
    const auto net = static_cast<std::int64_t>(query.alternate.size()) - static_cast<std::int64_t>(query.reference.size());
    haplotypes.inserted = std::max<std::int64_t>(0, net);
    haplotypes.deleted = std::max<std::int64_t>(0, -net);
    auto allele = query.alternate;
    std::transform(allele.begin(), allele.end(), allele.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    haplotypes.alternate = haplotypes.reference;
    haplotypes.alternate.replace(static_cast<std::size_t>(query.position - haplotypes.window_start), query.reference.size(), allele);
    const auto first = query.position - haplotypes.window_start;
    add_neighbors(haplotypes, alignments, filters, first, first + static_cast<std::int64_t>(query.reference.size()), anchored);
    if (anchored) add_rivals(haplotypes, alignments, filters);
    else add_rival_alleles(haplotypes, query, alignments, filters);
    return haplotypes;
}

// The quality on which a read's allele of a delins or a substitution of several
// bases is judged: the lowest of the bases beside it and of the bases that tell
// REF from ALT. Of more than three such bases only half must be good, or few reads
// would be left where qualities are low. REF and ALT are judged on the same number
// of bases: see call_allele. Bases beyond the ends of the read do not count.
// `junction` is the index in the read of the base before the allele.
std::optional<int> complex_allele_quality(const igv::Alignment& alignment, const VariantQuery& query,
                                          const std::int64_t junction, const std::size_t allele_length) {
    const auto quality_at = [&](const std::int64_t index) -> std::optional<int> {
        if (index < 0 || index >= std::ssize(alignment.sequence)) return std::nullopt;
        return base_quality_at(alignment, static_cast<std::size_t>(index));
    };
    std::vector<int> qualities;
    const bool same_length = query.reference.size() == query.alternate.size();
    for (std::size_t i = 0; i < std::min(query.reference.size(), query.alternate.size()); ++i) {
        if (same_length && query.reference[i] == query.alternate[i]) continue;
        if (const auto quality = quality_at(junction + 1 + static_cast<std::int64_t>(i))) qualities.push_back(*quality);
    }
    std::optional<int> lowest;
    if (!qualities.empty()) {
        std::sort(qualities.rbegin(), qualities.rend());
        const auto needed = std::max(std::min<std::size_t>(3, qualities.size()), (qualities.size() + 1) / 2);
        lowest = qualities[needed - 1];
    }
    for (const auto beside : {junction, junction + static_cast<std::int64_t>(allele_length) + 1}) {
        if (const auto quality = quality_at(beside)) lowest = std::min(lowest.value_or(*quality), *quality);
    }
    return lowest;
}

// Any other REF/ALT pair (a delins such as A>CCCGAGACC, a substitution of
// several bases, which aligners often write as an insertion and a deletion, or
// an indel without a shared first base) is called by sequence rather than by CIGAR event: the
// read's bases between the reference bases flanking REF are compared with
// REF and with ALT, so it does not matter how the aligner split the change
// into mismatches, insertions and deletions. The aligner may also put its gap
// over or beyond a flanking base. Try the aligned positions beside gaps as
// alternative flanks, so a nearby gap can stay outside the compared sequence.
// The bases between such flanks and the variant may include one mismatch, such
// as a nearby SNP; the variant's own bases may not.
// Reads without aligned bases at both flanks are no-calls. A nearby gap of the
// variant's net length must be included before accepting REF.
// `observed` receives the read's own bases in place of an ALT that changes the
// length by as much as the read does.
AlleleCall call_complex_allele(
    const igv::Alignment& alignment, const VariantQuery& query, const LocalHaplotypes& haplotypes, ReadBases* observed) {
    struct Block { std::int64_t start{}, length{}, read_index{}; };
    // The aligned positions on either side of an insertion or deletion, and its net length.
    struct Gap { std::int64_t before{}, after{}, net{}; };
    std::vector<Block> blocks;
    std::vector<Gap> gaps;
    auto reference_position = alignment.interval.start;
    std::int64_t read_position = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        switch (operation.operation) {
            case 'M': case '=': case 'X':
                blocks.push_back({reference_position, length, read_position});
                reference_position += length;
                read_position += length;
                break;
            case 'I':
                gaps.push_back({reference_position - 1, reference_position, length});
                read_position += length;
                break;
            case 'D':
                gaps.push_back({reference_position - 1, reference_position + length, -length});
                reference_position += length;
                break;
            case 'N':
                reference_position += length;
                break;
            case 'S':
                read_position += length;
                break;
            default:
                break;
        }
    }
    const auto start = query.position;
    const auto end = query.position + static_cast<std::int64_t>(query.reference.size());
    const auto net_change = static_cast<std::int64_t>(query.alternate.size()) - static_cast<std::int64_t>(query.reference.size());
    const auto window_end = haplotypes.window_start + static_cast<std::int64_t>(haplotypes.reference.size());
    const auto read_length = static_cast<std::int64_t>(alignment.sequence.size());
    const auto read_index = [&](const std::int64_t position) -> std::optional<std::int64_t> {
        for (const auto& block : blocks) {
            const auto index = block.read_index + position - block.start;
            if (position >= block.start && position < block.start + block.length && index < read_length) return index;
        }
        return std::nullopt;
    };
    const auto context = [&](const std::int64_t from, const std::int64_t to) {
        return from < to ? haplotypes.reference.substr(static_cast<std::size_t>(from - haplotypes.window_start),
                                                       static_cast<std::size_t>(to - from))
                         : std::string{};
    };
    const auto lowest_quality = [&](const std::int64_t from, const std::int64_t to) {
        int minimum = std::numeric_limits<int>::max();
        for (auto index = from; index < to; ++index) {
            minimum = std::min(minimum, base_quality_at(alignment, static_cast<std::size_t>(index)));
        }
        return minimum;
    };
    struct Flank { std::int64_t position, index; };
    const auto compare = [&](const Flank left, const Flank right, const bool allow_reference, const bool need_other) -> AlleleCall {
        if (left.index < 0 || right.index <= left.index) return {Allele::no_call, 0};
        const auto observed_change = (right.index - left.index) - (right.position - left.position);
        const bool may_be_alternate = observed_change == net_change;
        const bool may_be_reference = observed_change == 0 && allow_reference;
        if (may_be_alternate || may_be_reference) {
            auto between = alignment.sequence.substr(static_cast<std::size_t>(left.index + 1),
                                                      static_cast<std::size_t>(right.index - left.index - 1));
            std::transform(between.begin(), between.end(), between.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            const auto before = context(left.position + 1, start);
            const auto after = context(end, right.position);
            const auto mismatches = [](const std::string_view actual, const std::string_view expected) {
                return std::inner_product(actual.begin(), actual.end(), expected.begin(), 0, std::plus<>(), std::not_equal_to<>());
            };
            // A low-quality base that differs does not rule out either allele:
            // complex_allele_quality tells whether enough others are good. ALT may
            // not as well be another allele that as many reads carry.
            const auto same_allele = [&](const std::string& bases) {
                std::size_t usable = 0;
                for (std::size_t i = 0; i < bases.size(); ++i) {
                    const auto index = static_cast<std::size_t>(left.index) + 1 + before.size() + i;
                    const bool low_quality = base_quality_at(alignment, index) < haplotypes.minimum_base_quality;
                    if (!low_quality) ++usable;
                    if (!low_quality && between[before.size() + i] != bases[i]) return false;
                }
                return usable * 2 >= bases.size();
            };
            const auto matching_context = [&](const std::string& bases) {
                const std::string_view view(between);
                return mismatches(view.substr(0, before.size()), before)
                        + mismatches(view.substr(before.size() + bases.size()), after) <= 1;
            };
            const auto may_be_rival = [&] {
                const auto first = left.index + 1 + std::ssize(before);
                auto bases = read_bases(alignment, first, first + std::ssize(query.alternate), haplotypes.minimum_base_quality);
                const bool rival = std::any_of(haplotypes.rival_alleles.begin(), haplotypes.rival_alleles.end(), [&bases](const auto& allele) {
                    return agree(bases.known, allele);
                });
                if (observed && observed->raw.empty()) *observed = std::move(bases);
                return rival;
            };
            const auto junction = left.index + static_cast<std::int64_t>(before.size());
            const auto quality = [&](const std::string& bases) {
                return complex_allele_quality(alignment, query, junction, bases.size()).value_or(0);
            };
            if (may_be_alternate && matching_context(query.alternate) && !may_be_rival() && same_allele(query.alternate)) {
                return {Allele::alternate, quality(query.alternate)};
            }
            if (may_be_reference && matching_context(query.reference) && same_allele(query.reference)) return {Allele::reference, quality(query.reference)};
        }
        if (need_other) return {Allele::other, lowest_quality(left.index, right.index + 1)};
        return {Allele::no_call, 0};
    };

    const Flank left{start - 1, read_index(start - 1).value_or(-1)};
    const Flank right{end, read_index(end).value_or(-1)};
    auto called = compare(left, right, true, true);
    if (called.allele == Allele::alternate) return called;

    std::vector<std::int64_t> left_positions{left.position};
    std::vector<std::int64_t> right_positions{right.position};
    auto reference_left = left.position;
    auto reference_right = right.position;
    constexpr std::int64_t shift_margin = 10;
    for (const auto& gap : gaps) {
        if (gap.before < left.position && gap.before + 1 >= haplotypes.window_start) left_positions.push_back(gap.before);
        if (gap.after > right.position && gap.after <= window_end) right_positions.push_back(gap.after);
        const auto distance = std::max(left.position - gap.after, gap.before - right.position);
        if (gap.net == net_change && distance >= 0 && distance < shift_margin) {
            reference_left = std::min(reference_left, gap.before);
            reference_right = std::max(reference_right, gap.after);
        }
    }
    if (called.allele == Allele::reference && (reference_left < left.position || reference_right > right.position)) {
        called.allele = Allele::other;
    }
    if (left_positions.size() == 1 && right_positions.size() == 1) return called;

    std::sort(left_positions.rbegin(), left_positions.rend());
    std::sort(right_positions.begin(), right_positions.end());
    const auto aligned_flanks = [&](const std::vector<std::int64_t>& positions) {
        std::vector<Flank> flanks;
        for (const auto position : positions) {
            if (!flanks.empty() && flanks.back().position == position) continue;
            if (const auto index = read_index(position)) flanks.push_back({position, *index});
        }
        return flanks;
    };
    const auto left_flanks = aligned_flanks(left_positions);
    const auto right_flanks = aligned_flanks(right_positions);
    for (const auto first : left_flanks) {
        for (const auto last : right_flanks) {
            if (first.position == left.position && last.position == right.position) continue;
            const bool allow_reference = first.position <= reference_left && last.position >= reference_right;
            const auto widened = compare(first, last, allow_reference && called.allele != Allele::reference,
                                         called.allele == Allele::no_call);
            if (widened.allele == Allele::alternate) return widened;
            if (widened.allele != Allele::no_call) called = widened;
        }
    }
    return called;
}

// The same indel can be written at several positions when the bases around it
// repeat: deleting AAATGA or AATGAA from GAAATGAAG leaves the same sequence.
// Aligners usually pick the leftmost position while a report may use another.
// Returns ALT when the read's CIGAR has an indel of the query's length
// elsewhere and the read's bases from one placement to the other, with the
// shared REF/ALT bases, are those of the ALT haplotype. Reads with another
// indel among those bases do not qualify. When the bases agree as far as the
// haplotype is known but part of it is unknown, returns OTHER: the read has
// some indel here, so it must not count as REF.
std::optional<AlleleCall> shifted_indel_call(
    const igv::Alignment& alignment, const VariantQuery& query, const LocalHaplotypes& haplotypes) {
    struct Event {
        char operation{};
        std::int64_t position{};  // First deleted base, or the base after the insertion.
        std::int64_t length{};
        std::int64_t read_index{};
    };
    std::vector<Event> events;
    auto reference_position = alignment.interval.start;
    std::int64_t read_position = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        const char kind = operation.operation;
        if (kind == 'D' || kind == 'N' || (kind == 'I' && reference_position > alignment.interval.start)) {
            events.push_back({kind, reference_position, length, read_position});
        }
        if (kind == 'M' || kind == '=' || kind == 'X' || kind == 'D' || kind == 'N') reference_position += length;
        if (kind == 'M' || kind == '=' || kind == 'X' || kind == 'I' || kind == 'S') read_position += length;
    }
    const auto shared = static_cast<std::int64_t>(std::min(query.reference.size(), query.alternate.size()));
    const auto expected = query.position + shared;  // Where the query places the event.
    const char wanted = haplotypes.inserted > 0 ? 'I' : 'D';
    const auto wanted_length = std::max(haplotypes.inserted, haplotypes.deleted);
    std::optional<AlleleCall> unresolved;
    for (std::size_t chosen = 0; chosen < events.size(); ++chosen) {
        const auto& event = events[chosen];
        if (event.operation != wanted || event.length != wanted_length || event.position == expected) continue;
        const auto low = std::min(query.position, event.position);
        const auto high = std::max(expected, event.position) + haplotypes.deleted;
        bool another_event = false;
        for (std::size_t other = 0; other < events.size(); ++other) {
            const auto end = events[other].position + (events[other].operation == 'I' ? 0 : events[other].length);
            if (other != chosen && events[other].position <= high && end >= low) another_event = true;
        }
        if (another_event) continue;
        // Read index at which the query's placement of the event would fall.
        const auto junction = event.read_index + expected - event.position;
        const auto first = std::min(event.read_index, junction - shared);
        const auto last = std::max(event.read_index, junction) + haplotypes.inserted;
        const auto offset = haplotypes.anchor_index + 1 - junction;
        if (first < 0 || last > static_cast<std::int64_t>(alignment.sequence.size())
            || first + offset < 0 || last + offset > static_cast<std::int64_t>(haplotypes.alternate.size())) continue;
        // The two bases that call_allele would judge at the query's placement.
        const auto minimum_quality = std::min(
            base_quality_at(alignment, static_cast<std::size_t>(junction - 1)),
            base_quality_at(alignment, static_cast<std::size_t>(std::min(junction, static_cast<std::int64_t>(alignment.sequence.size()) - 1))));
        bool matches = true;
        bool known = true;
        for (auto index = first; index < last && matches; ++index) {
            const auto base = haplotypes.alternate[static_cast<std::size_t>(index + offset)];
            const auto read_base = std::toupper(static_cast<unsigned char>(alignment.sequence[static_cast<std::size_t>(index)]));
            if (base == 'N') known = false;
            else matches = read_base == static_cast<unsigned char>(base);
        }
        if (matches && known) return AlleleCall{Allele::alternate, minimum_quality};
        if (matches && !unresolved) unresolved = AlleleCall{Allele::other, minimum_quality};
    }
    return unresolved;
}

// Compares the read's bases near the indel with both haplotypes. In a repeat
// longer than that they fit both, and only bases farther away, where the read
// leaves the repeat, can decide: a tie is then settled on all the aligned
// bases around the site (near = false).
HaplotypeVerdict fit_indel_haplotypes(
    const igv::Alignment& alignment, const LocalHaplotypes& haplotypes, const bool near) {
    const auto read_length = static_cast<std::int64_t>(alignment.sequence.size());
    if (read_length == 0) return {HaplotypeFit::tie, 0};
    const auto span = std::max(haplotypes.inserted, haplotypes.deleted);
    const auto change = haplotypes.inserted - haplotypes.deleted;
    std::int64_t leading_clip = 0;
    for (const auto& operation : alignment.cigar) {
        if (operation.operation == 'H') continue;
        if (operation.operation == 'S') leading_clip += operation.length;
        break;
    }
    // Haplotype index of the read's first base if it carried no indel, going
    // by its bases at the site, which another gap before the site has moved.
    // A gap of this indel's own size may be the indel, which the fit near it
    // allows for.
    auto expected = alignment.interval.start - leading_clip - haplotypes.window_start;
    // The aligned bases around the site, as far as the read's first gap on
    // each side: beyond it they are out of step and may fit ALT by chance.
    auto block_start = leading_clip;
    auto block_end = read_length;
    auto reference_position = alignment.interval.start;
    std::int64_t read_position = 0;
    std::int64_t aligned_end = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::int64_t>(operation.length);
        const char kind = operation.operation;
        const bool aligned = kind == 'M' || kind == '=' || kind == 'X';
        const bool gap = kind == 'D' || kind == 'N' || (kind == 'I' && reference_position > alignment.interval.start);
        const bool own = kind == (haplotypes.inserted > 0 ? 'I' : 'D') && length == span;
        if (gap && !(near && own)) {
            if (reference_position <= haplotypes.window_start + haplotypes.anchor_index) {
                expected += kind == 'I' ? -length : length;
                block_start = read_position + (kind == 'I' ? length : 0);
            } else {
                block_end = std::min(block_end, read_position);
            }
        }
        if (aligned || kind == 'D' || kind == 'N') reference_position += length;
        if (aligned || kind == 'I' || kind == 'S') read_position += length;
        if (aligned) aligned_end = read_position;
    }
    block_end = std::min(block_end, aligned_end);
    // Only bases near the indel are compared at first, so adapter or other
    // clips far from it do not count against either haplotype.
    constexpr std::int64_t margin = 25;
    const auto first = near ? std::max<std::int64_t>(0, haplotypes.anchor_index - margin - expected)
                            : std::max(block_start, -expected);
    const auto last = near ? std::min(read_length, haplotypes.anchor_index + span + margin + 1 - expected)
                           : std::min(block_end, static_cast<std::int64_t>(haplotypes.reference.size()) - expected);
    if (last - first < 2) return {HaplotypeFit::tie, 0};
    const auto read_base = [&alignment](const std::int64_t index) {
        return static_cast<char>(std::toupper(static_cast<unsigned char>(alignment.sequence[static_cast<std::size_t>(index)])));
    };
    // A low-quality or ambiguous base must not distinguish the two placements.
    const auto usable = [&](const std::int64_t index) {
        const char base = read_base(index);
        return (base == 'A' || base == 'C' || base == 'G' || base == 'T')
            && base_quality_at(alignment, static_cast<std::size_t>(index)) >= haplotypes.minimum_base_quality;
    };
    struct Fit {
        std::int64_t mismatches = std::numeric_limits<std::int64_t>::max();
        std::int64_t offset{};
        const std::string* haplotype{};
        std::int64_t moved{};
    };
    // Small jitter covers aligners shifting an indel or the alignment start.
    constexpr std::int64_t jitter = 3;
    const auto best_fit = [&](const std::string& haplotype, const std::int64_t net, const std::int64_t context_net = 0,
                              const std::int64_t moved = 0) {
        Fit fit;
        fit.haplotype = &haplotype;
        fit.moved = moved;
        std::vector<std::int64_t> offsets;
        for (auto delta = -jitter; delta <= jitter; ++delta) {
            offsets.push_back(expected + delta);
            // A read anchored past the indel sits inserted bases further
            // into its haplotype, or deleted bases less far.
            if (net != 0) offsets.push_back(expected + net + delta);
            if (context_net == 0) continue;
            offsets.push_back(expected + context_net + delta);
            if (net != 0) offsets.push_back(expected + net + context_net + delta);
        }
        for (const auto offset : offsets) {
            std::int64_t mismatches = 0;
            std::int64_t compared = 0;
            for (auto index = first; index < last && mismatches < fit.mismatches; ++index) {
                const auto position = offset + index;
                if (position < 0 || position >= static_cast<std::int64_t>(haplotype.size())) continue;
                const auto expected_base = haplotype[static_cast<std::size_t>(position)];
                if (expected_base == 'N' || !usable(index)) continue;
                ++compared;
                if (read_base(index) != expected_base) ++mismatches;
            }
            // A placement must compare most of the bases to count.
            if (compared * 2 < last - first) continue;
            if (mismatches < fit.mismatches) {
                fit.mismatches = mismatches;
                fit.offset = offset;
            }
        }
        return fit;
    };
    auto reference_fit = best_fit(haplotypes.reference, 0);
    auto alternate_fit = best_fit(haplotypes.alternate, change);
    for (const auto& context : haplotypes.contexts) {
        const auto reference = best_fit(context.reference, 0, context.net, context.moved);
        const auto alternate = best_fit(context.alternate, change, context.net, context.moved);
        if (reference.mismatches < reference_fit.mismatches) reference_fit = reference;
        if (alternate.mismatches < alternate_fit.mismatches) alternate_fit = alternate;
    }
    // The lower quality of the two bases on either side of a junction, as in
    // call_allele. REF of a deletion and ALT of an insertion have a second
    // junction, for a read that starts beyond the first. A read inside a long
    // allele reaches neither, so two bases from its middle stand for it.
    const auto junction_quality = [&](const Fit& fit, const std::int64_t second_junction) {
        for (const auto junction : {haplotypes.anchor_index, second_junction}) {
            const auto index = junction + fit.moved - fit.offset;
            if (index >= first && index + 1 < last) {
                return std::min(base_quality_at(alignment, static_cast<std::size_t>(index)),
                                base_quality_at(alignment, static_cast<std::size_t>(index + 1)));
            }
        }
        const auto middle = first + (last - first) / 2;
        return std::min(base_quality_at(alignment, static_cast<std::size_t>(middle - 1)),
                        base_quality_at(alignment, static_cast<std::size_t>(middle)));
    };
    const auto tolerance = std::max<std::int64_t>(3, (last - first) / 10);
    if (std::min(reference_fit.mismatches, alternate_fit.mismatches) > tolerance) return {near ? HaplotypeFit::poor : HaplotypeFit::tie, 0};
    // Counting mismatches on different sets of bases can make an unknown
    // flank look like a perfect match. Verify the margin on the same usable
    // read bases, with known sequence at both winning placements.
    if (alternate_fit.mismatches < reference_fit.mismatches) {
        if (reference_fit.mismatches == std::numeric_limits<std::int64_t>::max()) return {HaplotypeFit::tie, 0};
        std::int64_t advantage = 0;
        for (auto index = first; index < last; ++index) {
            const auto r = reference_fit.offset + index;
            const auto a = alternate_fit.offset + index;
            if (r < 0 || r >= std::ssize(*reference_fit.haplotype) || a < 0 || a >= std::ssize(*alternate_fit.haplotype)
                || !usable(index)) continue;
            const auto ref = (*reference_fit.haplotype)[static_cast<std::size_t>(r)];
            const auto alt = (*alternate_fit.haplotype)[static_cast<std::size_t>(a)];
            if (ref == 'N' || alt == 'N') continue;
            advantage += (read_base(index) != ref) - (read_base(index) != alt);
        }
        if (advantage < 2) return near ? fit_indel_haplotypes(alignment, haplotypes, false)
                                       : HaplotypeVerdict{HaplotypeFit::tie, 0};
    }
    // ALT needs two bases of difference: one could be a sequencing error.
    // Subtract from REF so an unavailable ALT fit (INT64_MAX) cannot overflow.
    if (alternate_fit.mismatches <= reference_fit.mismatches - 2) {
        // Clipped bases that belong to neither allele, such as adapter, differ
        // from both, and by chance somewhat less from ALT.
        if (reference_fit.mismatches < 3 * alternate_fit.mismatches) return {HaplotypeFit::tie, 0};
        // The read must also fit ALT better than another indel that the sample
        // carries. A read that ends before the two differ fits both: it still
        // supports ALT unless the other is commoner, since a rarer one may be
        // ALT itself with a sequencing error, or is an insertion of the same
        // length that is as common, as in may_be_rival.
        auto rival_mismatches = std::numeric_limits<std::int64_t>::max();
        for (const auto& rival : haplotypes.rivals) {
            auto mismatches = best_fit(rival.bases, rival.net).mismatches;
            for (const auto& context : rival.contexts) mismatches = std::min(mismatches, best_fit(context.bases, rival.net, context.net).mismatches);
            const bool possible = rival.commoner || (rival.as_common && haplotypes.inserted > 0 && rival.net == haplotypes.inserted);
            if (possible || mismatches != alternate_fit.mismatches) rival_mismatches = std::min(rival_mismatches, mismatches);
        }
        if (rival_mismatches == alternate_fit.mismatches) return {HaplotypeFit::tie, 0};
        return {alternate_fit.mismatches < rival_mismatches ? HaplotypeFit::alternate : HaplotypeFit::rival,
                junction_quality(alternate_fit, haplotypes.anchor_index + haplotypes.inserted),
                alternate_fit.offset - alternate_fit.moved, alternate_fit.mismatches};
    }
    if (reference_fit.mismatches < alternate_fit.mismatches) {
        return {HaplotypeFit::reference, junction_quality(reference_fit, haplotypes.anchor_index + haplotypes.deleted),
                reference_fit.offset - reference_fit.moved, reference_fit.mismatches};
    }
    return near ? fit_indel_haplotypes(alignment, haplotypes, false) : HaplotypeVerdict{HaplotypeFit::tie, 0};
}

// Decides which reads count for VAF. A long deletion leaves REF two junctions
// to show and ALT only one, and an insertion the reverse, so counting every
// read that shows its allele would favor one of them. A read counts only if the
// same read of the other allele would count too: one of the same length with
// the same first sequenced base or, for a pair from random fragments, from a
// fragment with the same start and length. Each needs two known bases that
// differ from the other allele, whether that is aligned with its left or its
// right end.
class ComparableReads {
public:
    ComparableReads(const LocalHaplotypes& haplotypes, const std::vector<igv::Alignment>& alignments, const FilterSettings& filters)
        : haplotypes_(haplotypes), fixed_starts_(fixed_starts(alignments, filters)),
          left_reference_(differences(haplotypes.reference, haplotypes.alternate, 0)),
          left_alternate_(differences(haplotypes.alternate, haplotypes.reference, 0)),
          right_reference_(differences(haplotypes.reference, haplotypes.alternate, haplotypes.change())),
          right_alternate_(differences(haplotypes.alternate, haplotypes.reference, -haplotypes.change())) {}

    bool operator()(const igv::Alignment& alignment, const Allele allele) const {
        const bool reference = allele == Allele::reference;
        const auto own = haplotype_offset(alignment, reference);
        // The first sequenced base of a reverse read is its last one here.
        const bool reverse = (alignment.flags & flag_reverse) != 0;
        const bool paired = (alignment.flags & flag_paired) != 0;
        const auto moved = reverse && (fixed_starts_ || !paired) ? haplotypes_.change() : 0;
        const auto in_reference = reference ? own : own - moved;
        const auto in_alternate = reference ? own + moved : own;
        const auto read_length = std::ssize(alignment.sequence);
        return known_flanks(haplotypes_.reference, haplotypes_.deleted, in_reference, read_length)
            && known_flanks(haplotypes_.alternate, haplotypes_.inserted, in_alternate, read_length)
            && told_apart(alignment, left_reference_, in_reference) && told_apart(alignment, left_alternate_, in_alternate)
            && told_apart(alignment, right_reference_, in_reference) && told_apart(alignment, right_alternate_, in_alternate);
    }

private:
    using Positions = std::vector<std::int64_t>;

    // Where a run of aligned bases starts.
    struct Block { std::int64_t reference_start{}, read_index{}; };
    static std::vector<Block> aligned_blocks(const igv::Alignment& alignment) {
        std::vector<Block> blocks;
        auto reference_position = alignment.interval.start;
        std::int64_t read_position = 0;
        for (const auto& operation : alignment.cigar) {
            const auto length = static_cast<std::int64_t>(operation.length);
            const char kind = operation.operation;
            const bool aligned = kind == 'M' || kind == '=' || kind == 'X';
            if (aligned) blocks.push_back({reference_position, read_position});
            if (aligned || kind == 'D' || kind == 'N') reference_position += length;
            if (aligned || kind == 'I' || kind == 'S') read_position += length;
        }
        return blocks;
    }

    // Whether reads start at primers rather than anywhere: at least 3 of them
    // share the position of their first sequenced base, and so do one in 50 of
    // all pairs of reads. Up to about 50 primers, or offsets of primers, reach
    // that; random fragments share far fewer starts.
    static bool fixed_starts(const std::vector<igv::Alignment>& alignments, const FilterSettings& filters) {
        std::map<std::pair<bool, std::int64_t>, std::int64_t> starts;
        std::int64_t reads = 0;
        std::int64_t commonest = 0;
        std::int64_t pairs = 0;
        for (const auto& alignment : alignments) {
            if (!include_alignment(alignment, filters)) continue;
            const auto blocks = aligned_blocks(alignment);
            if (blocks.empty()) continue;
            ++reads;
            const bool reverse = (alignment.flags & flag_reverse) != 0;
            const auto start = reverse ? blocks.back().reference_start - blocks.back().read_index + std::ssize(alignment.sequence)
                                       : blocks.front().reference_start - blocks.front().read_index;
            const auto shared = ++starts[{reverse, start}];
            commonest = std::max(commonest, shared);
            pairs += shared - 1;
        }
        return commonest >= 3 && pairs * 2 * 50 >= reads * (reads - 1);
    }

    // Where one haplotype differs from the other, moved by `shift`. No read may
    // show the other's base, as just outside an amplicon: it counts as different.
    static Positions differences(const std::string& left, const std::string& right, const std::int64_t shift) {
        Positions positions;
        for (auto position = std::max<std::int64_t>(0, -shift); position < std::min<std::int64_t>(std::ssize(left), std::ssize(right) - shift); ++position) {
            const char base = left[static_cast<std::size_t>(position)];
            const char other = right[static_cast<std::size_t>(position + shift)];
            if (base != other && base != 'N') positions.push_back(position);
        }
        return positions;
    }

    // Index in the read's haplotype of its first base. An ALT read is aligned
    // on one side of the variant, and that side can be either.
    std::int64_t haplotype_offset(const igv::Alignment& alignment, const bool reference) const {
        const auto& haplotype = reference ? haplotypes_.reference : haplotypes_.alternate;
        const auto anchor = haplotypes_.window_start + haplotypes_.anchor_index;
        const auto blocks = aligned_blocks(alignment);
        const auto after = std::find_if(blocks.begin(), blocks.end(), [anchor](const Block& block) { return block.reference_start > anchor; });
        std::set<std::int64_t> offsets;
        const auto add = [&](const Block& block) {
            const auto offset = block.reference_start - block.read_index - haplotypes_.window_start;
            offsets.insert(offset);
            if (!reference) offsets.insert(offset + haplotypes_.change());
        };
        if (after != blocks.begin()) add(*std::prev(after));
        if (after != blocks.end()) add(*after);
        std::int64_t best = 0;
        std::int64_t most = -1;
        for (const auto offset : offsets) {
            const auto first = std::max<std::int64_t>(0, offset);
            const auto last = std::min<std::int64_t>(std::ssize(haplotype), offset + std::ssize(alignment.sequence));
            std::int64_t matches = 0;
            for (auto position = first; position < last; ++position) {
                matches += std::toupper(static_cast<unsigned char>(alignment.sequence[static_cast<std::size_t>(position - offset)]))
                    == haplotype[static_cast<std::size_t>(position)];
            }
            if (matches > most) { most = matches; best = offset; }
        }
        return best;
    }

    // Whether at least half of the bases beside the variant are known where a
    // read lies, on each side of it: fit_indel_haplotypes cannot place a read
    // that is clipped there otherwise.
    bool known_flanks(const std::string& haplotype, const std::int64_t length, const std::int64_t offset, const std::int64_t read_length) const {
        constexpr std::int64_t margin = 25;
        const auto known = [&](const std::int64_t from, const std::int64_t to) {
            const auto first = std::max({std::int64_t{0}, offset, from});
            const auto last = std::min<std::int64_t>({std::ssize(haplotype), offset + read_length, to});
            return first >= last || std::count(haplotype.begin() + first, haplotype.begin() + last, 'N') * 2 <= last - first;
        };
        const auto start = haplotypes_.anchor_index + 1;
        return known(start - margin, start) && known(start + length, start + length + margin);
    }

    // Whether the read has known bases at two of these positions.
    bool told_apart(const igv::Alignment& alignment, const Positions& positions, const std::int64_t offset) const {
        int found = 0;
        for (auto position = std::lower_bound(positions.begin(), positions.end(), offset); position != positions.end() && found < 2; ++position) {
            const auto index = *position - offset;
            if (index >= std::ssize(alignment.sequence)) break;
            const auto base = std::toupper(static_cast<unsigned char>(alignment.sequence[static_cast<std::size_t>(index)]));
            // SEQ '=' stands for a reference base, which is known.
            if ((base == 'A' || base == 'C' || base == 'G' || base == 'T' || base == '=')
                && base_quality_at(alignment, static_cast<std::size_t>(index)) >= haplotypes_.minimum_base_quality) ++found;
        }
        return found == 2;
    }

    const LocalHaplotypes& haplotypes_;
    bool fixed_starts_;
    Positions left_reference_;
    Positions left_alternate_;
    Positions right_reference_;
    Positions right_alternate_;
};

// Where the bases end that a read must show to be called.
std::int64_t required_end(const VariantQuery& query) {
    return query.position + static_cast<std::int64_t>(query.reference.size()) + (query.alternate.starts_with(query.reference) ? 1 : 0);
}

bool has_intron(const igv::Alignment& alignment) {
    return std::any_of(alignment.cigar.begin(), alignment.cigar.end(), [](const auto& operation) { return operation.operation == 'N'; });
}

// The read placed as if the introns beside the variant did not exist, so that
// the bases near it are those of the transcript. An intron over the variant
// stays: such a read does not show it.
igv::Alignment without_introns(const igv::Alignment& alignment, const VariantQuery& query) {
    auto placed = alignment;
    placed.cigar.clear();
    auto position = alignment.interval.start;
    for (const auto& operation : alignment.cigar) {
        const auto kind = operation.operation;
        const auto length = static_cast<std::int64_t>(operation.length);
        const bool before = position + length <= query.position;
        if (kind != 'N' || (!before && position < required_end(query))) placed.cigar.push_back(operation);
        else if (before) placed.interval.start += length;
        else placed.interval.end -= length;
        if (kind == 'M' || kind == '=' || kind == 'X' || kind == 'D' || kind == 'N') position += length;
    }
    return placed;
}

// Calls one variant's allele in each read. A delins or a substitution of
// several bases is called by call_complex_allele and everything else from the
// CIGAR by call_allele. An anchored indel that the CIGAR places elsewhere in a
// repeat is also ALT. For anchored indels of 3 bp or more the haplotype fit
// (built from alignments passing the filters) then refines the call:
// - a CIGAR ALT stands, and so does a CIGAR OTHER from a read with its own
//   insertion or deletion at the site: the exact indel, or a different one,
//   is decisive. An insertion that differs from ALT only in low-quality bases
//   is ALT, and one that may as well be another insertion as common is a no-call;
// - a clear ALT fit makes ALT of a CIGAR REF, no-call, or other OTHER (a read
//   that stops aligning inside the REF allele, or a mismatch in a long REF
//   allele): a clipped or shifted indel. If another indel in the reads fits
//   better still, the call is OTHER, and if it fits as well, a no-call;
// - a CIGAR REF that fits both haplotypes equally becomes a no-call, since
//   the read does not reach past the bases the two share (as in a read that
//   ends inside a tandem duplication);
// - a deletion no-call whose bases clearly fit only the reference becomes REF.
class AlleleCaller {
public:
    AlleleCaller(VariantQuery query, const std::vector<igv::Alignment>& alignments, const FilterSettings& filters)
        : query_(std::move(query)), haplotypes_(transcript_haplotypes(query_, alignments, filters)) {
        if (haplotypes_) place_rivals(*haplotypes_);
    }
    const std::optional<LocalHaplotypes>& haplotypes() const { return haplotypes_; }
    // The read without the introns beside the variant, or nothing if it has none or they do not matter.
    std::optional<igv::Alignment> spliced(const igv::Alignment& alignment) const {
        if (!haplotypes_ || !has_intron(alignment)) return std::nullopt;
        return without_introns(alignment, query_);
    }
    AlleleCall operator()(const igv::Alignment& alignment) const {
        const auto placed = spliced(alignment);
        return resolve(placed ? *placed : alignment);
    }

private:
    static std::optional<LocalHaplotypes> transcript_haplotypes(const VariantQuery& query, const std::vector<igv::Alignment>& alignments,
                                                                const FilterSettings& filters) {
        if (std::none_of(alignments.begin(), alignments.end(), has_intron)) return local_haplotypes(query, alignments, filters);
        std::vector<igv::Alignment> placed;
        std::array<std::vector<igv::Alignment>, 2> forms;  // Reads that retain the introns, and spliced ones.
        for (const auto& alignment : alignments) {
            if (!include_alignment(alignment, filters)) continue;
            auto read = without_introns(alignment, query);
            if (has_intron(read)) continue;
            forms[has_intron(alignment) ? 1 : 0].push_back(read);
            placed.push_back(std::move(read));
        }
        auto haplotypes = local_haplotypes(query, placed, filters);
        if (!haplotypes || forms[0].empty() || forms[1].empty()) return haplotypes;
        // The commonest bases follow one form. Reads of the other are compared with their own.
        for (const auto& reads : forms) {
            auto reference = commonest_bases(reads, filters, haplotypes->window_start, haplotypes->reference.size());
            // Reads that end at the exon's edge leave the bases beyond it unknown, which any read would fit.
            for (std::size_t i = 0; i < reference.size(); ++i) if (reference[i] == 'N') reference[i] = haplotypes->reference[i];
            const auto first = static_cast<std::size_t>(query.position - haplotypes->window_start);
            reference.replace(first, query.reference.size(), haplotypes->reference.substr(first, query.reference.size()));
            if (reference == haplotypes->reference) continue;
            const auto allele = haplotypes->alternate.substr(first, query.alternate.size());
            auto alternate = reference;
            alternate.replace(first, query.reference.size(), allele);
            haplotypes->contexts.push_back({std::move(reference), std::move(alternate)});
        }
        return haplotypes;
    }

    AlleleCall resolve(const igv::Alignment& alignment) const {
        // A reference skip is not observation of a genomic junction. SAM SEQ '='
        // stands for the reference base at its aligned position. The query
        // supplies REF, and other reads the bases around it, which can show an
        // indel that is clipped or placed elsewhere. Where they stay unknown near
        // the variant (see needed_bases), the read is not called: it could be an
        // ALT read that looks like REF.
        // An exact ALT is not called either, or VAF would count only ALT reads.
        const bool equals = alignment.sequence.find('=') != std::string::npos;
        const auto known_start = haplotypes_ ? haplotypes_->window_start : query_.position;
        const auto& known = haplotypes_ ? haplotypes_->reference : query_.reference;
        const auto known_end = known_start + static_cast<std::int64_t>(known.size());
        const auto end = query_.position + static_cast<std::int64_t>(query_.reference.size());
        const auto [needed_start, needed_end] = equals && haplotypes_ ? needed_bases(alignment) : std::pair{query_.position, end};
        std::optional<igv::Alignment> resolved;
        auto pos = alignment.interval.start;
        std::size_t index = 0;
        for (const auto& operation : alignment.cigar) {
            const auto kind = operation.operation;
            const auto length = static_cast<std::int64_t>(operation.length);
            const bool aligned = kind == 'M' || kind == '=' || kind == 'X';
            if (kind == 'N' && pos < required_end(query_) && pos + length > query_.position) return {Allele::no_call, 0};
            if (equals && aligned) {
                for (auto at = std::max(pos, known_start); at < std::min(pos + length, known_end); ++at) {
                    const auto i = index + static_cast<std::size_t>(at - pos);
                    if (i < alignment.sequence.size() && alignment.sequence[i] == '=') {
                        const char base = known[static_cast<std::size_t>(at - known_start)];
                        if (base == 'N' && at >= needed_start && at < needed_end && (at < query_.position || at >= end)) {
                            return {Allele::no_call, 0};
                        }
                        if (!resolved) resolved = alignment;
                        resolved->sequence[i] = base;
                    }
                }
            }
            if (aligned || kind == 'D' || kind == 'N') pos += length;
            if (aligned || kind == 'I' || kind == 'S') index += static_cast<std::size_t>(length);
        }
        return call(resolved ? *resolved : alignment);
    }

    // The reference interval whose bases decide a read's call: around the variant,
    // and as far as a gap of its size that the aligner may have placed elsewhere.
    std::pair<std::int64_t, std::int64_t> needed_bases(const igv::Alignment& alignment) const {
        constexpr std::int64_t margin = 30;
        const auto reference_size = static_cast<std::int64_t>(query_.reference.size());
        const auto alternate_size = static_cast<std::int64_t>(query_.alternate.size());
        const auto net = alternate_size - reference_size;
        auto first = query_.position - margin;
        auto last = query_.position + std::max(reference_size, alternate_size) + margin;
        auto position = alignment.interval.start;
        for (const auto& operation : alignment.cigar) {
            const auto kind = operation.operation;
            const auto length = static_cast<std::int64_t>(operation.length);
            const auto next = position + (kind == 'M' || kind == '=' || kind == 'X' || kind == 'D' || kind == 'N' ? length : 0);
            if ((kind == 'I' && length == net) || (kind == 'D' && length == -net)) {
                first = std::min(first, position - 1);
                last = std::max(last, next + 1);
            }
            position = next;
        }
        return {first, last};
    }

    AlleleCall call(const igv::Alignment& alignment) const {
        if (!anchored_or_single_base(query_)) {
            const auto called = call_complex_allele(alignment, query_, *haplotypes_);
            if (called.allele == Allele::no_call) return fit_complex_allele(alignment);
            if (called.allele == Allele::other && has_neighbor()) {
                if (const auto fitted = fit_complex_allele(alignment, true); fitted.allele != Allele::no_call) return fitted;
            }
            return called;
        }
        const auto cigar_call = call_allele(alignment, query_);
        if (cigar_call.allele == Allele::alternate && haplotypes_ && may_be_rival(alignment)) return {Allele::no_call, 0};
        if (!haplotypes_ || cigar_call.allele == Allele::alternate) return cigar_call;
        if (const auto shifted = shifted_indel_call(alignment, query_, *haplotypes_);
            shifted && (shifted->allele == Allele::alternate || cigar_call.allele == Allele::reference)) {
            return shifted->allele == Allele::alternate && may_be_rival(alignment) ? AlleleCall{Allele::no_call, 0} : *shifted;
        }
        if (cigar_call.allele == Allele::other && indel_at_site(alignment)) {
            if (const auto called = low_quality_alternate(alignment)) return *called;
            if (!has_neighbor()) return cigar_call;
            const auto verdict = fit_indel_haplotypes(alignment, *haplotypes_);
            if (verdict.mismatches > 1) return cigar_call;
            if (verdict.fit == HaplotypeFit::alternate) return {Allele::alternate, verdict.minimum_base_quality};
            if (verdict.fit == HaplotypeFit::reference) return {Allele::reference, verdict.minimum_base_quality};
            return cigar_call;
        }
        const auto verdict = fit_indel_haplotypes(alignment, *haplotypes_);
        switch (verdict.fit) {
            case HaplotypeFit::alternate: return {Allele::alternate, verdict.minimum_base_quality};
            case HaplotypeFit::reference:
                // A fitted reference cannot supply a missing insertion flank.
                if (haplotypes_->inserted > 0 || cigar_call.allele == Allele::reference) return cigar_call;
                return {Allele::reference, verdict.minimum_base_quality};
            case HaplotypeFit::rival: return {Allele::other, verdict.minimum_base_quality};
            case HaplotypeFit::tie: return {Allele::no_call, 0};
            case HaplotypeFit::poor: return cigar_call;
        }
        return cigar_call;
    }

    // Whether the sample carries another insertion or deletion near the variant.
    // An aligner may then write the two as one gap, which shows neither.
    bool has_neighbor() const {
        return std::any_of(haplotypes_->contexts.begin(), haplotypes_->contexts.end(), [](const auto& context) { return context.net != 0; });
    }

    // The call of a read that is clipped at, or ends within, a delins or a
    // substitution of several bases. As in call_complex_allele, the variant's
    // own bases must match, and it is judged on the quality of the same bases.
    // With `exact`, at most one base near the variant may differ. A read that ends
    // within a substitution is not called: another one can share the bases it shows.
    AlleleCall fit_complex_allele(const igv::Alignment& alignment, const bool exact = false) const {
        const auto& haplotypes = *haplotypes_;
        const auto first = query_.position - haplotypes.window_start;
        const auto verdict = fit_indel_haplotypes(alignment, haplotypes);
        if (exact && verdict.mismatches > 1) return {Allele::no_call, 0};
        const auto offset = verdict.offset;
        if (haplotypes.change() == 0 && (offset > first || offset + std::ssize(alignment.sequence) < first + std::ssize(query_.reference))) {
            return {Allele::no_call, 0};
        }
        const auto quality = [&](const std::string& allele) {
            return complex_allele_quality(alignment, query_, first - 1 - offset, allele.size()).value_or(verdict.minimum_base_quality);
        };
        if (verdict.fit == HaplotypeFit::reference) return {Allele::reference, quality(query_.reference)};
        if (verdict.fit != HaplotypeFit::alternate) return {Allele::no_call, 0};
        const auto last = std::min(first + std::ssize(query_.alternate), offset + std::ssize(alignment.sequence));
        for (auto position = std::max(first, offset); position < last; ++position) {
            const auto index = static_cast<std::size_t>(position - offset);
            if (base_quality_at(alignment, index) >= haplotypes.minimum_base_quality
                && std::toupper(static_cast<unsigned char>(alignment.sequence[index])) != haplotypes.alternate[static_cast<std::size_t>(position)]) {
                return {Allele::no_call, 0};
            }
        }
        return {Allele::alternate, quality(query_.alternate)};
    }

    // Whether the read's insertion may as well be another one that at least as
    // many reads carry, since they differ only where the read is low-quality.
    bool may_be_rival(const igv::Alignment& alignment) const {
        const auto possible = [this](const LocalHaplotypes::Rival& rival) { return rival.as_common && rival.net == haplotypes_->inserted; };
        if (haplotypes_->inserted == 0 || std::none_of(haplotypes_->rivals.begin(), haplotypes_->rivals.end(), possible)) return false;
        const auto events = indel_events(alignment, *haplotypes_);
        return std::any_of(events.begin(), events.end(), [&](const auto& event) {
            if (event.net != haplotypes_->inserted || !event.agrees(haplotypes_->alternate)) return false;
            const auto haplotype = event.applied(haplotypes_->reference);
            return std::any_of(haplotypes_->rivals.begin(), haplotypes_->rivals.end(), [&](const auto& rival) { return possible(rival) && agree(haplotype, rival.bases); });
        });
    }

    // ALT when the read's insertion differs from ALT only in low-quality bases,
    // unless it may as well be another insertion that as many reads carry.
    std::optional<AlleleCall> low_quality_alternate(const igv::Alignment& alignment) const {
        if (haplotypes_->inserted == 0) return std::nullopt;
        const auto layout = layout_for(alignment);
        const auto anchor = query_.position + static_cast<std::int64_t>(query_.reference.size()) - 1;
        const auto insertion = layout.insertions_after.find(anchor);
        if (insertion == layout.insertions_after.end() || deleted_at(layout, anchor + 1)
            || !sequence_matches(layout, query_.position, query_.reference)) return std::nullopt;
        if (!insertion_agrees(insertion->second, std::string_view(query_.alternate).substr(query_.reference.size()),
                              haplotypes_->minimum_base_quality) || may_be_rival(alignment)) return std::nullopt;
        return AlleleCall{Allele::alternate, std::min(covered_quality(layout, anchor, 1).value_or(0), insertion->second.qualities.front())};
    }

    // Whether the read's CIGAR has an insertion after a REF base, or a
    // deletion touching the REF allele or the base after it.
    bool indel_at_site(const igv::Alignment& alignment) const {
        const auto layout = layout_for(alignment);
        const auto start = query_.position;
        const auto end = query_.position + static_cast<std::int64_t>(query_.reference.size());
        const auto insertion = layout.insertions_after.lower_bound(start);
        if (insertion != layout.insertions_after.end() && insertion->first < end) return true;
        return std::any_of(layout.deletions.begin(), layout.deletions.end(), [&](const auto& deletion) {
            return !deletion.reference_skip && deletion.interval.start <= end && deletion.interval.end > start;
        });
    }

    VariantQuery query_;
    std::optional<LocalHaplotypes> haplotypes_;
};

// Adds one alignment to a count window by walking its CIGAR directly. Bases
// below minimum_base_quality go to low_quality; a deletion counts at every
// deleted base (reference skips do not); an insertion counts at the base it
// follows when its weakest base passes minimum_base_quality.
void tally_alignment(BaseCountWindow& window, const igv::Alignment& alignment, const int minimum_base_quality) {
    const auto in_window = [&window](const std::int64_t position) {
        return position >= window.start && position < window.end;
    };
    const auto slot = [&window](const std::int64_t position) {
        return static_cast<std::size_t>(position - window.start);
    };
    auto reference_position = alignment.interval.start;
    std::size_t read_position = 0;
    for (const auto& operation : alignment.cigar) {
        const auto length = static_cast<std::size_t>(operation.length);
        switch (operation.operation) {
            case 'M': case '=': case 'X':
                for (std::size_t i = 0; i < length && read_position + i < alignment.sequence.size(); ++i) {
                    const auto position = reference_position + static_cast<std::int64_t>(i);
                    if (!in_window(position)) continue;
                    const auto index = slot(position);
                    if (base_quality_at(alignment, read_position + i) < minimum_base_quality) {
                        ++window.low_quality[index];
                        continue;
                    }
                    switch (std::toupper(static_cast<unsigned char>(alignment.sequence[read_position + i]))) {
                        case 'A': ++window.a[index]; break;
                        case 'C': ++window.c[index]; break;
                        case 'G': ++window.g[index]; break;
                        case 'T': ++window.t[index]; break;
                        case '=': ++window.reference_matches[index]; break;
                        default: ++window.n[index]; break;
                    }
                }
                reference_position += static_cast<std::int64_t>(length);
                read_position += length;
                break;
            case 'I':
                if (read_position < alignment.sequence.size() && reference_position > alignment.interval.start
                    && in_window(reference_position - 1)) {
                    // As in the VAF calculation, the first inserted base decides, whatever the length.
                    if (base_quality_at(alignment, read_position) >= minimum_base_quality) ++window.insertions[slot(reference_position - 1)];
                }
                read_position += length;
                break;
            case 'D': {
                const auto first = std::max(reference_position, window.start);
                const auto last = std::min(reference_position + static_cast<std::int64_t>(length), window.end);
                for (auto position = first; position < last; ++position) ++window.deletions[slot(position)];
                reference_position += static_cast<std::int64_t>(length);
                break;
            }
            case 'N':
                reference_position += static_cast<std::int64_t>(length);
                break;
            case 'S':
                read_position += length;
                break;
            default:
                break;
        }
    }
}

std::optional<std::string> tag_value(const igv::Alignment& alignment, const std::string& name) {
    const auto found = std::find_if(alignment.tags.begin(), alignment.tags.end(), [&](const auto& tag) { return tag.name == name; });
    if (found == alignment.tags.end() || found->value.empty()) return std::nullopt;
    return found->value;
}

std::string choose_tag(const std::vector<const igv::Alignment*>& alignments, const FilterSettings& filters) {
    if (filters.molecule_mode == MoleculeMode::raw_reads) return {};
    if (filters.molecule_mode == MoleculeMode::selected_tag) return filters.molecule_tag;
    for (const std::string candidate : {"MI", "RX", "UB"}) {
        const auto tagged = std::count_if(alignments.begin(), alignments.end(), [&](const auto* alignment) {
            return tag_value(*alignment, candidate).has_value();
        });
        if (tagged > 0 && static_cast<double>(tagged) / static_cast<double>(alignments.size()) >= 0.9) return candidate;
    }
    return {};
}

bool has_read_name(const igv::Alignment& alignment) {
    return !alignment.name.empty() && alignment.name != "*";
}

// Read names are unique only within a read group: merged BAMs can reuse them.
// A read name has no spaces, so the key cannot match another name.
std::string template_key(const igv::Alignment& alignment) {
    const auto read_group = tag_value(alignment, "RG");
    return "pair|" + alignment.name + (read_group ? " RG=" + *read_group : std::string{});
}

// Groups reads by a molecule tag. A read without the tag takes it from another
// read of its template, so that a pair with one untagged mate stays one molecule.
// So does a pair whose mates disagree, which counts under both tags together.
// MI and a custom tag name the molecule by themselves, and so do the cell and
// UMI of CB and UB: the fragments of one tagged transcript start at different
// positions. RX, or UB without a CB, is a bare UMI that unrelated fragments can
// share, so it counts together with the position of the fragment.
class MoleculeKeys {
public:
    explicit MoleculeKeys(std::string tag) : tag_(std::move(tag)) {}

    void add(const igv::Alignment& alignment) {
        if (tag_.empty() || !has_read_name(alignment)) return;
        learn(tags_, alignment, tag_);
        if (tag_ == "UB") learn(cells_, alignment, "CB");
        if (tag_ != "RX" && tag_ != "UB") return;
        const auto own = placement(alignment);
        const auto [known, added] = placements_.try_emplace(template_key(alignment), own);
        if (!added) known->second = std::min(known->second, own);
    }

    // Empty when neither the read nor its template has the tag.
    std::string operator()(const igv::Alignment& alignment) const {
        if (tag_.empty()) return {};
        const auto value = find(tags_, alignment, tag_);
        if (!value || (tag_ != "RX" && tag_ != "UB")) return value.value_or(std::string{});
        if (tag_ == "UB") {
            if (const auto cell = find(cells_, alignment, "CB")) return *cell + '|' + *value;
        }
        const auto known = has_read_name(alignment) ? placements_.find(template_key(alignment)) : placements_.end();
        const auto [extra_line, contig, start, length] = known == placements_.end() ? placement(alignment) : known->second;
        std::ostringstream key;
        key << *value << '|' << contig << ':' << start << '|' << length;
        return key.str();
    }

private:
    using Values = std::unordered_map<std::string, std::set<std::string>>;  // By template.
    using Placement = std::tuple<bool, std::string, std::int64_t, std::int64_t>;

    // Where the read says its fragment lies. A template uses the first of its
    // reads' answers, primary alignments before others, so that outdated mate
    // fields or a supplementary alignment cannot split it.
    static Placement placement(const igv::Alignment& alignment) {
        auto start = alignment.interval.start;
        if (alignment.mate && alignment.mate->contig == alignment.interval.contig) start = std::min(start, alignment.mate->start);
        return {(alignment.flags & (flag_secondary | flag_supplementary)) != 0, alignment.interval.contig, start,
                std::abs(static_cast<std::int64_t>(alignment.template_length))};
    }

    // The tag without the strand of a duplex molecule. Before duplex consensus,
    // MI ends in /A or /B, and RX gives the two UMIs in opposite orders.
    static std::optional<std::string> value_of(const igv::Alignment& alignment, const std::string& name) {
        auto value = tag_value(alignment, name);
        if (!value) return value;
        if (name == "MI" && value->size() > 2 && (value->ends_with("/A") || value->ends_with("/B"))) {
            value->resize(value->size() - 2);
        } else if (const auto dash = value->find('-'); name == "RX" && dash != std::string::npos && dash == value->rfind('-')) {
            const auto first = value->substr(0, dash);
            const auto second = value->substr(dash + 1);
            if (second < first) value = second + '-' + first;
        }
        return value;
    }

    static void learn(Values& values, const igv::Alignment& alignment, const std::string& name) {
        if (auto value = value_of(alignment, name)) values[template_key(alignment)].insert(std::move(*value));
    }

    static std::optional<std::string> find(const Values& values, const igv::Alignment& alignment, const std::string& name) {
        if (!has_read_name(alignment)) return value_of(alignment, name);
        const auto known = values.find(template_key(alignment));
        if (known == values.end()) return value_of(alignment, name);
        std::string joined;
        for (const auto& value : known->second) joined += (joined.empty() ? "" : "+") + value;
        return joined;
    }

    std::string tag_;
    Values tags_;
    Values cells_;
    std::unordered_map<std::string, Placement> placements_;
};

bool same_template(const igv::Alignment& left, const igv::Alignment& right) {
    return has_read_name(left) && left.name == right.name && tag_value(left, "RG") == tag_value(right, "RG");
}

// Opposite mates of one template that are flagged as a proper pair, wherever
// their mate fields point.
bool opposite_mates(const igv::Alignment& left, const igv::Alignment& right) {
    constexpr auto proper = flag_paired | flag_proper_pair;
    if ((left.flags & right.flags & proper) != proper || !same_template(left, right)) return false;
    return ((left.flags & flag_first_mate) && (right.flags & flag_second_mate))
        || ((left.flags & flag_second_mate) && (right.flags & flag_first_mate));
}

// The two alignments must also point at each other. Otherwise they may be
// different templates with one name, or alternate placements of a pair. Only a
// supplementary alignment is linked one way: it points at the primary mate,
// which points back at the primary line of the split read.
bool proper_mates(const igv::Alignment& left, const igv::Alignment& right) {
    if (!opposite_mates(left, right)) return false;
    const auto points_at = [](const igv::Alignment& from, const igv::Alignment& to) {
        return from.mate && from.mate->contig == to.interval.contig && from.mate->start == to.interval.start;
    };
    const auto line = [](const igv::Alignment& alignment) {
        return alignment.flags & (flag_secondary | flag_supplementary);
    };
    if (line(left) == flag_supplementary && line(right) == 0) return points_at(left, right);
    if (line(right) == flag_supplementary && line(left) == 0) return points_at(right, left);
    return points_at(left, right) && points_at(right, left);
}

// HTSlib returns the same records in file order for overlapping windows.
// Preserve repeated anonymous records within a window, while recognizing
// each one again when another locus fetches it. Include qualities and tags.
struct WindowRecordKeys {
    std::unordered_map<std::string, std::size_t> anonymous;

    std::string operator()(const igv::Alignment& alignment) {
        if (has_read_name(alignment)) return alignment.raw_record;
        return alignment.raw_record + '\t' + std::to_string(++anonymous[alignment.raw_record]);
    }
};

void add_count(EvidenceCounts& counts, const Allele allele, const bool reverse) {
    switch (allele) {
        case Allele::reference:
            ++counts.reference_reads;
            if (reverse) ++counts.reference_reverse_reads; else ++counts.reference_forward_reads;
            break;
        case Allele::alternate:
            ++counts.alternate_reads;
            if (reverse) ++counts.alternate_reverse_reads; else ++counts.alternate_forward_reads;
            break;
        case Allele::other: ++counts.other_reads; break;
        case Allele::no_call: break;
    }
}

void add_molecule_count(EvidenceCounts& counts, const Allele allele) {
    switch (allele) {
        case Allele::reference: ++counts.reference_molecules; break;
        case Allele::alternate: ++counts.alternate_molecules; break;
        case Allele::other: case Allele::no_call: ++counts.other_molecules; break;
    }
}

// The vote held by more than half of a molecule's reads or fragments. The most
// common vote is not enough: it can hold half of them or fewer.
template <typename Vote>
std::optional<Vote> majority_vote(const std::map<Vote, int>& votes) {
    int total = 0;
    for (const auto& [vote, count] : votes) {
        (void)vote;
        total += count;
    }
    for (const auto& [vote, count] : votes) {
        if (count > total - count) return vote;
    }
    return std::nullopt;
}

Allele consensus_allele(const std::vector<Allele>& calls) {
    std::map<Allele, int> votes;
    for (const auto call : calls) ++votes[call];
    return majority_vote(votes).value_or(Allele::other);
}

VariantEvidence evaluate_variant(const igv::AlignmentReader& reader, const VariantQuery& submitted, const FilterSettings& filters) {
    VariantEvidence evidence;
    evidence.query = submitted;
    evidence.minimum_base_quality = filters.minimum_base_quality;
    const auto [variant, alignments] = place_variant(reader, submitted, filters);
    const AlleleCaller call(variant, alignments, filters);
    std::optional<ComparableReads> comparable;
    if (call.haplotypes()) comparable.emplace(*call.haplotypes(), alignments, filters);
    struct CalledRead {
        const igv::Alignment* alignment{};
        AlleleCall call{};
    };
    std::vector<CalledRead> called_reads;
    std::vector<const igv::Alignment*> callable_alignments;
    for (const auto& alignment : alignments) {
        ++evidence.overlapping_alignments;
        if (!include_alignment(alignment, filters)) {
            ++evidence.filtered_alignments;
            continue;
        }
        const auto placed = call.spliced(alignment);
        const auto& read = placed ? *placed : alignment;
        const auto called = call(read);
        if (called.allele == Allele::no_call) {
            ++evidence.uncallable_alignments;
            continue;
        }
        if (called.minimum_base_quality < filters.minimum_base_quality) {
            ++evidence.low_base_quality_alignments;
            continue;
        }
        if (comparable && called.allele != Allele::other && !(*comparable)(read, called.allele)) {
            ++evidence.uncallable_alignments;
            if (called.allele == Allele::alternate) ++evidence.counts.alternate_reads_outside_vaf;
            continue;
        }
        called_reads.push_back({&alignment, called});
        callable_alignments.push_back(&alignment);
    }
    const auto selected_tag = choose_tag(callable_alignments, filters);
    MoleculeKeys molecule_key(selected_tag);
    for (const auto& alignment : alignments) if (include_alignment(alignment, filters)) molecule_key.add(alignment);
    std::unordered_map<std::string, std::vector<Allele>> molecule_calls;
    bool used_fragment_fallback = false;
    bool anonymous = false;
    for (const auto& called_read : called_reads) {
        const auto& alignment = *called_read.alignment;
        const auto called = called_read.call;
        const bool reverse = (alignment.flags & flag_reverse) != 0;
        if (!selected_tag.empty() && !tag_value(alignment, selected_tag)) ++evidence.reads_missing_molecule_tag;
        auto molecule_id = molecule_key(alignment);
        if (molecule_id.empty()) {
            if (has_read_name(alignment)) {
                molecule_id = template_key(alignment);
                used_fragment_fallback = true;
            } else {
                // Even identical records may be distinct anonymous reads.
                molecule_id = "read|" + std::to_string(evidence.reads.size());
                anonymous = true;
            }
        }
        std::string summary = allele_name(called.allele);
        summary += " mapQ=";
        summary += std::to_string(static_cast<int>(alignment.mapping_quality));
        summary += " baseQ=";
        summary += std::to_string(called.minimum_base_quality);
        summary += " CIGAR=";
        for (const auto& operation : alignment.cigar) {
            summary += std::to_string(operation.length);
            summary += operation.operation;
        }
        evidence.reads.push_back({alignment.name, called.allele, reverse, alignment.mapping_quality,
                                  called.minimum_base_quality, molecule_id, std::move(summary)});
        add_count(evidence.counts, called.allele, reverse);
        molecule_calls[molecule_id].push_back(called.allele);
    }
    for (const auto& [identifier, calls] : molecule_calls) {
        (void)identifier;
        add_molecule_count(evidence.counts, consensus_allele(calls));
    }
    evidence.molecule_counts_available = !molecule_calls.empty();
    evidence.molecule_tag_used = selected_tag.empty() ? "paired fragments by read name" : selected_tag;
    if (!selected_tag.empty() && used_fragment_fallback) evidence.molecule_tag_used += " + pair fallback";
    if (anonymous) evidence.molecule_tag_used += " + unnamed reads counted individually";
    const bool molecule_threshold_met = evidence.molecule_counts_available
        && evidence.counts.alternate_molecules >= filters.minimum_alternate_molecules;
    evidence.passes_thresholds = evidence.counts.alternate_reads >= filters.minimum_alternate_reads
        && evidence.counts.allele_fraction() >= filters.minimum_variant_allele_fraction
        && molecule_threshold_met;
    return evidence;
}

double log_choose(const int n, const int k) {
    if (k < 0 || k > n) return -std::numeric_limits<double>::infinity();
    return std::lgamma(static_cast<double>(n + 1)) - std::lgamma(static_cast<double>(k + 1))
        - std::lgamma(static_cast<double>(n - k + 1));
}

double hypergeometric_probability(const int x, const int row_one, const int column_one, const int total) {
    return std::exp(log_choose(column_one, x) + log_choose(total - column_one, row_one - x) - log_choose(total, row_one));
}

}  // namespace

std::string evidence_cache_key(const VariantQuery& submitted, const FilterSettings& filters) {
    const auto query = trimmed_alleles(submitted);
    std::ostringstream key;
    key << contig_key(query.contig) << ':' << query.position << ':'
        << query.reference.size() << ':' << query.reference << ':'
        << query.alternate.size() << ':' << query.alternate << '|'
        << filters.minimum_mapping_quality << ':' << filters.minimum_base_quality << ':'
        << filters.include_duplicates << ':' << filters.include_secondary << ':' << filters.include_supplementary << ':'
        << std::setprecision(std::numeric_limits<double>::max_digits10) << filters.minimum_variant_allele_fraction << ':'
        << filters.minimum_alternate_reads << ':' << filters.minimum_alternate_molecules << ':'
        << static_cast<int>(filters.molecule_mode) << ':' << filters.molecule_tag;
    return key.str();
}

double EvidenceCounts::allele_fraction() const noexcept {
    const auto denominator = informative_read_depth();
    return denominator == 0 ? 0.0 : static_cast<double>(alternate_reads) / static_cast<double>(denominator);
}

double EvidenceCounts::molecule_allele_fraction() const noexcept {
    const auto denominator = molecule_depth();
    return denominator == 0 ? 0.0 : static_cast<double>(alternate_molecules) / static_cast<double>(denominator);
}

std::optional<double> EvidenceCounts::strand_bias_p_value() const noexcept {
    if (alternate_reads == 0 || reference_reads == 0) return std::nullopt;
    const int forward = reference_forward_reads + alternate_forward_reads;
    const int reverse = reference_reverse_reads + alternate_reverse_reads;
    const int total = forward + reverse;
    if (forward == 0 || reverse == 0 || total == 0) return std::nullopt;
    const int minimum = std::max(0, alternate_reads - reverse);
    const int maximum = std::min(alternate_reads, forward);
    const auto observed = hypergeometric_probability(alternate_forward_reads, alternate_reads, forward, total);
    double p_value = 0.0;
    for (int x = minimum; x <= maximum; ++x) {
        const auto probability = hypergeometric_probability(x, alternate_reads, forward, total);
        if (probability <= observed + 1e-12) p_value += probability;
    }
    return std::min(1.0, p_value);
}

std::string evidence_caution(const EvidenceCounts& counts) {
    const auto share = std::to_string(counts.other_reads) + " of " + std::to_string(counts.depth()) + " reads";
    if (counts.mostly_neither_allele()) {
        return share + " match neither REF nor ALT. Check the genome build, position, and REF allele, "
                       "or look for another variant here.";
    }
    if (counts.alternate_reads == 0 && counts.alternate_reads_outside_vaf > 0) {
        return std::to_string(counts.alternate_reads_outside_vaf) + " ALT read(s) found, but not comparable with REF, so not in VAF.";
    }
    if (counts.other_reads >= 3 && counts.other_reads * 5 >= counts.depth()) {
        return share + " show another allele and are left out of VAF.";
    }
    return {};
}

std::string allele_name(const Allele allele) {
    switch (allele) {
        case Allele::reference: return "REF";
        case Allele::alternate: return "ALT";
        case Allele::other: return "OTHER";
        case Allele::no_call: return "NO_CALL";
    }
    return "UNKNOWN";
}

std::string phase_name(const PhaseClassification classification) {
    switch (classification) {
        case PhaseClassification::cis: return "cis";
        case PhaseClassification::trans: return "trans";
        case PhaseClassification::indeterminate: return "indeterminate";
        case PhaseClassification::too_far_apart: return "too far apart to phase";
    }
    return "indeterminate";
}

std::string dev_local_phase_name(const DevLocalPhaseClassification classification) {
    switch (classification) {
        case DevLocalPhaseClassification::cis: return "cis";
        case DevLocalPhaseClassification::trans: return "trans";
        case DevLocalPhaseClassification::unresolved: return "unresolved";
    }
    return "unresolved";
}

EvidenceEngine::EvidenceEngine(igv::Resource resource) {
    auto first = open_allowed_alignments(resource);
    if (!first->indexed()) throw std::runtime_error("An indexed BAM, CRAM, or SAM resource is required (.bai, .csi, or .crai).");
    const auto limit = reader_handle_limit(resource);
    reader_ = std::make_unique<PooledAlignmentReader>(resource, std::move(first), limit);
    if (resource.reference_uri) reference_ = igv::open_fasta({.uri = *resource.reference_uri});
}

bool EvidenceEngine::indexed() const noexcept { return reader_->indexed(); }

PhaseEvidence EvidenceEngine::phase_pair(
    const VariantQuery& first, const VariantQuery& second, const FilterSettings& filters) const {
    validate_filters(filters);
    validate_variant_shape(first);
    validate_variant_shape(second);

    PhaseEvidence evidence;
    evidence.first = first;
    evidence.second = second;
    evidence.gene = first.gene.empty() ? second.gene : first.gene;

    const auto first_contig = resolve_contig(reader_->sequences(), first.contig);
    const auto second_contig = resolve_contig(reader_->sequences(), second.contig);
    if (!first_contig) throw std::invalid_argument("Phasing contig is not present in the alignment header: " + first.contig);
    if (!second_contig) throw std::invalid_argument("Phasing contig is not present in the alignment header: " + second.contig);
    evidence.first.contig = *first_contig;
    evidence.second.contig = *second_contig;

    const auto validate_bounds_and_reference = [this](const VariantQuery& query, const std::string& requested_contig) {
        const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
            return item.name == query.contig;
        });
        if (sequence == reader_->sequences().end()
            || query.position + static_cast<std::int64_t>(query.reference.size()) > sequence->length) {
            throw std::invalid_argument("Phasing variant is outside the contig bounds.");
        }
        if (!reference_) return;
        const auto reference_contig = resolve_contig(reference_->sequences(), requested_contig);
        if (!reference_contig) {
            throw std::invalid_argument("Phasing contig is not present in the configured reference: " + requested_contig);
        }
        auto observed = reference_->get({*reference_contig, query.position,
            query.position + static_cast<std::int64_t>(query.reference.size())});
        std::transform(observed.begin(), observed.end(), observed.begin(), [](const unsigned char base) {
            return static_cast<char>(std::toupper(base));
        });
        if (observed != query.reference) {
            throw std::invalid_argument("Phasing query REF allele does not match the configured reference (observed "
                + observed + ").");
        }
    };
    validate_bounds_and_reference(evidence.first, first.contig);
    validate_bounds_and_reference(evidence.second, second.contig);

    if (*first_contig != *second_contig) {
        evidence.classification = PhaseClassification::too_far_apart;
        evidence.reason = "The variants are on different contigs, so no sequenced molecule can link them.";
        return evidence;
    }
    const auto first_variant = trimmed_alleles(evidence.first);
    const auto second_variant = trimmed_alleles(evidence.second);
    evidence.genomic_distance = first_variant.position > second_variant.position
        ? first_variant.position - second_variant.position
        : second_variant.position - first_variant.position;

    const auto [first_placed, first_alignments] = place_variant(*reader_, first_variant, filters);
    const auto [second_placed, second_alignments] = place_variant(*reader_, second_variant, filters);
    struct CalledAlignment {
        const igv::Alignment* alignment{};
        int locus{};
        Allele allele = Allele::no_call;
    };
    std::vector<CalledAlignment> called_alignments;
    std::vector<const igv::Alignment*> callable_alignments;
    const auto collect_calls = [&](const auto& alignments, const VariantQuery& variant, const int locus) {
        const AlleleCaller caller(variant, alignments, filters);
        for (const auto& alignment : alignments) {
            if (!include_alignment(alignment, filters)) continue;
            const auto call = caller(alignment);
            if (call.allele == Allele::no_call || call.minimum_base_quality < filters.minimum_base_quality) continue;
            called_alignments.push_back({&alignment, locus, call.allele});
            callable_alignments.push_back(&alignment);
        }
    };
    collect_calls(first_alignments, first_placed, 0);
    collect_calls(second_alignments, second_placed, 1);

    const auto selected_tag = choose_tag(callable_alignments, filters);
    MoleculeKeys molecule_key(selected_tag);
    for (const auto* alignments : {&first_alignments, &second_alignments}) {
        for (const auto& alignment : *alignments) if (include_alignment(alignment, filters)) molecule_key.add(alignment);
    }
    struct PhaseCall {
        Allele allele = Allele::no_call;
        std::string alignment_record;
        const igv::Alignment* alignment{};
    };
    struct MoleculeCalls {
        std::vector<PhaseCall> first;
        std::vector<PhaseCall> second;
    };
    std::unordered_map<std::string, MoleculeCalls> molecule_calls;
    bool used_fragment_fallback = false;
    std::array<WindowRecordKeys, 2> record_keys;
    for (const auto& called : called_alignments) {
        if (!selected_tag.empty() && !tag_value(*called.alignment, selected_tag)) ++evidence.reads_missing_molecule_tag;
        auto molecule_id = molecule_key(*called.alignment);
        const auto record = record_keys[static_cast<std::size_t>(called.locus)](*called.alignment);
        if (molecule_id.empty()) {
            molecule_id = has_read_name(*called.alignment) ? template_key(*called.alignment) : "record|" + record;
            used_fragment_fallback = true;
        }
        auto& calls = molecule_calls[molecule_id];
        (called.locus == 0 ? calls.first : calls.second).push_back(
            {called.allele, record, called.alignment});
    }
    evidence.molecule_tag_used = selected_tag.empty() ? "paired fragments by read name" : selected_tag;
    if (!selected_tag.empty() && used_fragment_fallback) evidence.molecule_tag_used += " + pair fallback";

    const auto is_informative_allele = [](const Allele allele) {
        return allele == Allele::reference || allele == Allele::alternate;
    };
    bool mates_mismatched = false;
    bool both_observed = false;
    int split_molecules = 0;
    std::map<std::pair<Allele, Allele>, int> split_fragments;
    for (const auto& [identifier, calls] : molecule_calls) {
        (void)identifier;
        // Call both loci in each physically linked fragment first, and only then
        // let the fragments that share a tag vote, each with its pair of alleles.
        // Votes at one locus at a time could join alleles of different fragments.
        struct Observation {
            const PhaseCall* call{};
            std::size_t locus{};
        };
        std::map<std::string, std::vector<Observation>> templates;
        const auto add_observations = [&](const std::vector<PhaseCall>& observations, const std::size_t locus) {
            for (const auto& call : observations) {
                templates[has_read_name(*call.alignment) ? template_key(*call.alignment)
                                                         : "record|" + call.alignment_record].push_back({&call, locus});
            }
        };
        add_observations(calls.first, 0);
        add_observations(calls.second, 1);
        // One name can still cover several fragments: alternate placements, or
        // a merged BAM without read groups. Follow the links between its reads.
        std::vector<std::array<std::vector<Allele>, 2>> fragments;
        for (auto& [name, remaining] : templates) {
            (void)name;
            const auto& reads = remaining;
            const bool mates_expected = std::any_of(reads.begin(), reads.end(), [&](const Observation& a) {
                return a.locus == 0 && std::any_of(reads.begin(), reads.end(), [&](const Observation& b) {
                    return b.locus == 1 && opposite_mates(*a.call->alignment, *b.call->alignment);
                });
            });
            bool template_linked = false;
            while (!remaining.empty()) {
                std::vector<Observation> fragment{remaining.back()};
                remaining.pop_back();
                for (std::size_t index = 0; index < fragment.size(); ++index) {
                    const auto& read = *fragment[index].call;
                    const auto linked = std::partition(remaining.begin(), remaining.end(), [&](const Observation& other) {
                        return read.alignment_record != other.call->alignment_record
                            && !proper_mates(*read.alignment, *other.call->alignment);
                    });
                    fragment.insert(fragment.end(), linked, remaining.end());
                    remaining.erase(linked, remaining.end());
                }
                std::array<std::vector<Allele>, 2> alleles;
                for (const auto& observation : fragment) alleles[observation.locus].push_back(observation.call->allele);
                if (alleles[0].empty() || alleles[1].empty()) continue;
                template_linked = true;
                fragments.push_back(std::move(alleles));
            }
            mates_mismatched = mates_mismatched || (mates_expected && !template_linked);
        }
        using AllelePair = std::pair<Allele, Allele>;
        constexpr AllelePair uninformative{Allele::other, Allele::other};
        std::map<AllelePair, int> votes;
        for (const auto& alleles : fragments) {
            const AllelePair pair{consensus_allele(alleles[0]), consensus_allele(alleles[1])};
            ++votes[is_informative_allele(pair.first) && is_informative_allele(pair.second) ? pair : uninformative];
        }
        both_observed = both_observed || !votes.empty();
        const auto winner = majority_vote(votes);
        if (!winner || *winner == uninformative) {
            if (!winner && !votes.empty()) {
                ++split_molecules;
                for (const auto& [pair, count] : votes) split_fragments[pair] += count;
            }
            ++evidence.counts.noninformative_molecules;
            continue;
        }
        const auto [first_call, second_call] = *winner;
        if (first_call == Allele::alternate && second_call == Allele::alternate) {
            ++evidence.counts.alternate_alternate;
        } else if (first_call == Allele::alternate) {
            ++evidence.counts.alternate_reference;
        } else if (second_call == Allele::alternate) {
            ++evidence.counts.reference_alternate;
        } else {
            ++evidence.counts.reference_reference;
        }
    }

    // Show how the fragments split in molecules left out for want of a majority.
    const auto finish = [&] {
        if (split_molecules > 0) {
            using enum Allele;
            std::ostringstream split;
            split << " Molecules without a majority: " << split_molecules << " (linked fragments: AB="
                  << split_fragments[{alternate, alternate}] << ", Ab=" << split_fragments[{alternate, reference}]
                  << ", aB=" << split_fragments[{reference, alternate}] << ", ab=" << split_fragments[{reference, reference}]
                  << ", ambiguous=" << split_fragments[{other, other}] << ").";
            evidence.reason += split.str();
        }
        return evidence;
    };
    const bool overlapping = first_variant.position < second_variant.position + static_cast<std::int64_t>(second_variant.reference.size())
        && second_variant.position < first_variant.position + static_cast<std::int64_t>(first_variant.reference.size());
    const std::string overlapping_reason = "The variants overlap. A read with one ALT allele counts as OTHER for "
        "the other variant, so these counts cannot phase them.";
    const auto informative = evidence.counts.informative_molecules();
    evidence.direct_phasing_possible = informative > 0;
    if (!evidence.direct_phasing_possible) {
        if (split_molecules > 0) {
            evidence.direct_phasing_possible = true;
            evidence.classification = PhaseClassification::indeterminate;
            evidence.reason = "Linked fragments that share a molecule tag or read name disagree about the phase.";
            return finish();
        }
        if (both_observed) {
            evidence.direct_phasing_possible = true;
            evidence.classification = PhaseClassification::indeterminate;
            evidence.reason = overlapping ? overlapping_reason
                : "Molecules cover both positions, but none has a clear REF or ALT allele at both.";
            return finish();
        }
        evidence.classification = PhaseClassification::too_far_apart;
        evidence.reason = mates_mismatched
            ? "Mates cover both variant positions, but their mate coordinates do not match each other, so they were not linked."
            : "No high-quality molecule directly observed both variant positions.";
        return finish();
    }

    const int cis_support = evidence.counts.cis_supporting_molecules();
    const int trans_support = evidence.counts.trans_supporting_molecules();
    const int alternate_bearing = cis_support + trans_support;
    if (alternate_bearing == 0) {
        evidence.classification = PhaseClassification::indeterminate;
        evidence.reason = overlapping ? overlapping_reason
            : "Of the molecules with a clear REF or ALT allele at both positions, none contains either alternate allele.";
        return finish();
    }
    const auto cis_conflict_fraction = static_cast<double>(trans_support) / static_cast<double>(alternate_bearing);
    const auto trans_conflict_fraction = evidence.counts.trans_conflict_fraction();
    const bool cis_call = cis_support >= filters.minimum_phasing_support
        && cis_conflict_fraction <= filters.maximum_phasing_conflict_fraction;
    const bool trans_call = evidence.counts.alternate_reference >= filters.minimum_phasing_support
        && evidence.counts.reference_alternate >= filters.minimum_phasing_support
        && trans_conflict_fraction <= filters.maximum_phasing_conflict_fraction;

    if (cis_call && !trans_call) {
        evidence.classification = PhaseClassification::cis;
        evidence.discordant_molecules = trans_support;
        evidence.discordant_fraction = cis_conflict_fraction;
        evidence.reason = "ALT/ALT molecules meet the configured support and conflict thresholds.";
    } else if (trans_call && !cis_call) {
        evidence.classification = PhaseClassification::trans;
        evidence.discordant_molecules = cis_support;
        evidence.discordant_fraction = trans_conflict_fraction;
        evidence.reason = "Reciprocal ALT/REF and REF/ALT molecules meet the configured support and conflict thresholds.";
    } else {
        evidence.classification = PhaseClassification::indeterminate;
        evidence.discordant_molecules = std::min(cis_support, trans_support);
        evidence.discordant_fraction = static_cast<double>(evidence.discordant_molecules)
            / static_cast<double>(alternate_bearing);
        if (cis_support > 0 && trans_support > 0) {
            evidence.reason = "Conflicting cis- and trans-supporting molecules exceed the configured conflict threshold.";
        } else {
            evidence.reason = "Direct linkage was observed, but the configured molecule-support threshold was not met.";
        }
    }
    return finish();
}

std::vector<DevLocalPhaseEvidence> EvidenceEngine::dev_local_phase(
    const std::vector<VariantQuery>& variants, const FilterSettings& filters, const std::atomic<bool>* cancel) const {
    const auto check_cancel = [cancel] {
        if (cancel != nullptr && cancel->load(std::memory_order_relaxed)) throw CalculationCancelled();
    };
    validate_filters(filters);
    if (variants.size() < 2) return {};
    constexpr double minimum_rare_marker_fraction = 0.02;
    constexpr double maximum_rare_marker_fraction = 0.20;
    constexpr double minimum_common_marker_fraction = 0.30;
    const int minimum_marker_support = std::max(3, filters.minimum_phasing_support);
    const int minimum_marker_base_quality = std::max(30, filters.minimum_base_quality);
    const int minimum_marker_mapping_quality = std::max(30, filters.minimum_mapping_quality);

    // Keep the first submitted spelling for display, but use one trimmed
    // coordinate system for recruitment, marker exclusion and allele calls.
    const auto target_key = [](const VariantQuery& query) {
        return std::tie(query.contig, query.position, query.reference, query.alternate);
    };
    std::map<std::tuple<std::string, std::int64_t, std::string, std::string>, VariantQuery> submitted;
    std::vector<VariantQuery> resolved;
    for (auto variant : variants) {
        validate_variant_shape(variant);
        const auto contig = resolve_contig(reader_->sequences(), variant.contig);
        if (!contig) throw std::invalid_argument("Dev local phasing contig is not present in the alignment header: " + variant.contig);
        variant.contig = *contig;
        const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
            return item.name == variant.contig;
        });
        if (sequence == reader_->sequences().end()
            || variant.position + static_cast<std::int64_t>(variant.reference.size()) > sequence->length) {
            throw std::invalid_argument("Dev local phasing variant is outside the contig bounds.");
        }
        auto target = place_variant(*reader_, trimmed_alleles(variant), filters).query;
        if (submitted.try_emplace(target_key(target), std::move(variant)).second) {
            resolved.push_back(std::move(target));
        }
    }
    std::sort(resolved.begin(), resolved.end(), [&](const auto& left, const auto& right) {
        return target_key(left) < target_key(right);
    });
    if (resolved.size() < 2) return {};

    std::vector<igv::Alignment> alignments;
    std::unordered_set<std::string> seen_alignments;
    for (const auto& variant : resolved) {
        check_cancel();
        WindowRecordKeys record_key;
        for (auto alignment : reader_->get(variant.query_window())) {
            if (!include_alignment(alignment, filters)) continue;
            const auto key = record_key(alignment);
            if (seen_alignments.insert(key).second) alignments.push_back(std::move(alignment));
        }
    }

    // Recruit reads iteratively through high-confidence rare markers. This is deliberately bounded to the
    // targeted interval: amplicon gaps remain gaps rather than being hidden by an unbounded regional scan.
    const bool one_contig = std::all_of(resolved.begin(), resolved.end(), [&](const auto& variant) {
        return variant.contig == resolved.front().contig;
    });
    if (one_contig && !alignments.empty()) {
        const auto interval_start = resolved.front().position;
        const auto interval_end = resolved.back().position
            + static_cast<std::int64_t>(std::max(resolved.back().reference.size(), resolved.back().alternate.size()));
        std::set<std::int64_t> queried_positions;
        std::unordered_set<std::string> queried_mates;
        for (const auto& variant : resolved) queried_positions.insert(variant.position);
        constexpr std::size_t maximum_recruited_alignments = 100000;
        constexpr std::size_t maximum_marker_queries = 2000;
        constexpr int maximum_recruitment_rounds = 32;
        for (int round = 0; round < maximum_recruitment_rounds; ++round) {
            const auto alignment_snapshot_size = alignments.size();
            for (std::size_t index = 0; index < alignment_snapshot_size; ++index) {
                const auto& alignment = alignments[index];
                if (!has_read_name(alignment) || !alignment.mate
                    || alignment.mate->contig != resolved.front().contig
                    || alignment.mate->start < interval_start || alignment.mate->start >= interval_end
                    || (alignment.flags & (flag_paired | flag_proper_pair)) != (flag_paired | flag_proper_pair)) continue;
                const auto mate_query_key = template_key(alignment) + '\t' + std::to_string(alignment.interval.start)
                    + '|' + std::to_string(alignment.mate->start);
                if (!queried_mates.insert(mate_query_key).second) continue;
                check_cancel();
                const auto mate_start = alignment.mate->start;
                auto mates = reader_->get({alignment.mate->contig, mate_start, mate_start + 1});
                std::erase_if(mates, [&](const auto& mate) {
                    return !proper_mates(alignment, mate) || !include_alignment(mate, filters);
                });
                // Adding to alignments invalidates the reference to this one.
                for (auto& mate : mates) {
                    if (seen_alignments.insert(mate.raw_record).second) alignments.push_back(std::move(mate));
                }
            }
            std::vector<const igv::Alignment*> round_pointers;
            round_pointers.reserve(alignments.size());
            for (const auto& alignment : alignments) round_pointers.push_back(&alignment);
            MoleculeKeys round_key(choose_tag(round_pointers, filters));
            for (const auto& alignment : alignments) round_key.add(alignment);
            std::unordered_map<std::string, std::vector<const igv::Alignment*>> round_groups;
            for (const auto& alignment : alignments) {
                auto key = round_key(alignment);
                if (key.empty()) {
                    const bool proper_pair = has_read_name(alignment)
                        && (alignment.flags & (flag_paired | flag_proper_pair)) == (flag_paired | flag_proper_pair);
                    key = proper_pair ? template_key(alignment) : "record|" + std::to_string(&alignment - alignments.data());
                }
                round_groups[key].push_back(&alignment);
            }
            std::map<std::int64_t, std::map<char, int>> round_site_counts;
            std::map<std::int64_t, std::map<char, std::uint8_t>> round_site_strands;
            for (const auto& [identifier, records] : round_groups) {
                (void)identifier;
                std::map<std::int64_t, std::map<char, int>> votes;
                std::map<std::int64_t, std::map<char, std::uint8_t>> vote_strands;
                for (const auto* alignment : records) {
                    if (alignment->mapping_quality < minimum_marker_mapping_quality) continue;
                    const auto strand = static_cast<std::uint8_t>((alignment->flags & flag_reverse) != 0 ? 2 : 1);
                    for (const auto& [position, base_and_quality] : layout_for(*alignment).bases) {
                        const auto base = base_and_quality.first;
                        if (position < interval_start || position >= interval_end
                            || base_and_quality.second < minimum_marker_base_quality
                            || (base != 'A' && base != 'C' && base != 'G' && base != 'T')) continue;
                        ++votes[position][base];
                        vote_strands[position][base] |= strand;
                    }
                }
                for (const auto& [position, base_votes] : votes) {
                    if (const auto base = majority_vote(base_votes)) {
                        ++round_site_counts[position][*base];
                        round_site_strands[position][*base] |= vote_strands[position][*base];
                    }
                }
            }
            std::vector<std::int64_t> frontier;
            for (const auto& [position, counts] : round_site_counts) {
                if (queried_positions.contains(position)) continue;
                std::vector<std::pair<char, int>> supported;
                int total = 0;
                for (const auto& [base, count] : counts) {
                    total += count;
                    if (count >= minimum_marker_support) supported.emplace_back(base, count);
                }
                if (supported.size() != 2 || total == 0) continue;
                std::sort(supported.begin(), supported.end(), [](const auto& left, const auto& right) {
                    return left.second > right.second;
                });
                const auto rare_fraction = static_cast<double>(supported[1].second) / static_cast<double>(total);
                const bool rare_candidate = rare_fraction >= minimum_rare_marker_fraction
                    && rare_fraction <= maximum_rare_marker_fraction
                    && round_site_strands[position][supported[1].first] == 3;
                const bool common_candidate = rare_fraction >= minimum_common_marker_fraction
                    && round_site_strands[position][supported[0].first] == 3
                    && round_site_strands[position][supported[1].first] == 3;
                if (rare_candidate || common_candidate) frontier.push_back(position);
            }
            if (frontier.empty()) break;
            bool added = false;
            for (const auto position : frontier) {
                if (queried_positions.size() >= maximum_marker_queries) break;
                check_cancel();
                queried_positions.insert(position);
                WindowRecordKeys record_key;
                for (auto alignment : reader_->get({resolved.front().contig, position, position + 1})) {
                    if (!include_alignment(alignment, filters)) continue;
                    const auto key = record_key(alignment);
                    if (seen_alignments.insert(key).second) {
                        alignments.push_back(std::move(alignment));
                        added = true;
                        if (alignments.size() >= maximum_recruited_alignments) break;
                    }
                }
                if (alignments.size() >= maximum_recruited_alignments) break;
            }
            if (!added || alignments.size() >= maximum_recruited_alignments
                || queried_positions.size() >= maximum_marker_queries) break;
        }
    }
    std::vector<const igv::Alignment*> alignment_pointers;
    alignment_pointers.reserve(alignments.size());
    for (const auto& alignment : alignments) alignment_pointers.push_back(&alignment);
    const auto selected_tag = choose_tag(alignment_pointers, filters);

    MoleculeKeys molecule_key(selected_tag);
    for (const auto& alignment : alignments) molecule_key.add(alignment);
    std::unordered_map<std::string, std::vector<const igv::Alignment*>> grouped_alignments;
    int reads_missing_tag = 0;
    bool used_fragment_fallback = false;
    for (const auto& alignment : alignments) {
        if (!selected_tag.empty() && !tag_value(alignment, selected_tag)) ++reads_missing_tag;
        auto molecule_id = molecule_key(alignment);
        if (molecule_id.empty()) {
            const bool proper_pair = has_read_name(alignment)
                && (alignment.flags & (flag_paired | flag_proper_pair)) == (flag_paired | flag_proper_pair);
            molecule_id = proper_pair ? template_key(alignment) : "record|" + std::to_string(&alignment - alignments.data());
            used_fragment_fallback = true;
        }
        grouped_alignments[molecule_id].push_back(&alignment);
    }

    // A tag may contain several unrelated templates. Keep the source of
    // each vote in such families so every marker edge has a physical link.
    struct Sources {
        using Reads = std::vector<const igv::Alignment*>;
        std::map<std::size_t, Reads> alternate;
        std::map<std::pair<std::int64_t, char>, Reads> bases;

        static bool linked(const Reads& first, const Reads& second) {
            for (auto* a : first) {
                for (auto* b : second) {
                    if (a == b || proper_mates(*a, *b)) return true;
                }
            }
            return false;
        }
    };
    struct MoleculeObservations {
        std::vector<Allele> targets;
        std::map<std::int64_t, char> bases;
        std::map<std::int64_t, std::uint8_t> base_strands;
        std::unique_ptr<Sources> sources;

        bool links_target(std::size_t target, std::int64_t position) const {
            return !sources || Sources::linked(sources->alternate.at(target), sources->bases.at({position, bases.at(position)}));
        }
        bool links_markers(std::int64_t a, std::int64_t b) const {
            return !sources || Sources::linked(sources->bases.at({a, bases.at(a)}), sources->bases.at({b, bases.at(b)}));
        }
    };
    std::vector<AlleleCaller> callers;
    callers.reserve(resolved.size());
    for (const auto& target : resolved) callers.emplace_back(target, alignments, filters);
    std::vector<MoleculeObservations> molecules;
    molecules.reserve(grouped_alignments.size());
    for (const auto& [identifier, records] : grouped_alignments) {
        (void)identifier;
        check_cancel();
        MoleculeObservations molecule;
        if (records.size() > 2 || (records.size() == 2 && !proper_mates(*records[0], *records[1]))) {
            molecule.sources = std::make_unique<Sources>();
        }
        molecule.targets.resize(resolved.size(), Allele::no_call);
        for (std::size_t target = 0; target < resolved.size(); ++target) {
            std::vector<Allele> calls;
            for (const auto* alignment : records) {
                const auto call = callers[target](*alignment);
                if (call.allele != Allele::no_call && call.minimum_base_quality >= filters.minimum_base_quality) {
                    calls.push_back(call.allele);
                    if (molecule.sources && call.allele == Allele::alternate) {
                        molecule.sources->alternate[target].push_back(alignment);
                    }
                }
            }
            if (!calls.empty()) molecule.targets[target] = consensus_allele(calls);
        }
        std::map<std::int64_t, std::map<char, int>> base_votes;
        std::map<std::int64_t, std::map<char, std::uint8_t>> base_vote_strands;
        for (const auto* alignment : records) {
            if (alignment->mapping_quality < minimum_marker_mapping_quality) continue;
            const auto strand = static_cast<std::uint8_t>((alignment->flags & flag_reverse) != 0 ? 2 : 1);
            const auto layout = layout_for(*alignment);
            for (const auto& [position, base_and_quality] : layout.bases) {
                const auto base = base_and_quality.first;
                if (base_and_quality.second < minimum_marker_base_quality
                    || (base != 'A' && base != 'C' && base != 'G' && base != 'T')) continue;
                ++base_votes[position][base];
                if (molecule.sources) molecule.sources->bases[{position, base}].push_back(alignment);
                base_vote_strands[position][base] |= strand;
            }
        }
        for (const auto& [position, votes] : base_votes) {
            if (const auto base = majority_vote(votes)) {
                molecule.bases[position] = *base;
                molecule.base_strands[position] = base_vote_strands[position][*base];
            }
        }
        molecules.push_back(std::move(molecule));
    }

    const auto overlaps_target = [&](const std::int64_t position) {
        return std::any_of(resolved.begin(), resolved.end(), [&](const auto& variant) {
            const auto length = std::max(variant.reference.size(), variant.alternate.size());
            return variant.position <= position
                && position < variant.position + static_cast<std::int64_t>(length);
        });
    };
    std::map<std::int64_t, std::map<char, int>> site_counts;
    std::map<std::int64_t, std::map<char, std::uint8_t>> site_strands;
    for (const auto& molecule : molecules) {
        for (const auto& [position, base] : molecule.bases) {
            if (!overlaps_target(position)) {
                ++site_counts[position][base];
                site_strands[position][base] |= molecule.base_strands.at(position);
            }
        }
    }
    struct Marker {
        std::int64_t position{};
        char common_allele{};
        char rare_allele{};
        int rare_support{};
        int total_depth{};
    };
    std::vector<Marker> markers;
    for (const auto& [position, counts] : site_counts) {
        std::vector<std::pair<char, int>> supported;
        int total = 0;
        for (const auto& [base, count] : counts) {
            total += count;
            if (count >= minimum_marker_support) supported.emplace_back(base, count);
        }
        if (supported.size() != 2 || total == 0) continue;
        std::sort(supported.begin(), supported.end(), [](const auto& left, const auto& right) {
            return left.second != right.second ? left.second > right.second : left.first < right.first;
        });
        const auto rare_fraction = static_cast<double>(supported[1].second) / static_cast<double>(total);
        if (rare_fraction < minimum_rare_marker_fraction || rare_fraction > maximum_rare_marker_fraction
            || site_strands[position][supported[1].first] != 3) continue;
        markers.push_back({position, supported[0].first, supported[1].first, supported[1].second, total});
    }

    const auto marker_present = [&](const MoleculeObservations& molecule, const std::size_t marker) {
        const auto base = molecule.bases.find(markers[marker].position);
        return base != molecule.bases.end() && base->second == markers[marker].rare_allele;
    };
    struct Anchor { std::size_t marker{}; int support{}; };
    std::vector<std::vector<Anchor>> anchors(resolved.size());
    for (std::size_t target = 0; target < resolved.size(); ++target) {
        check_cancel();
        for (std::size_t marker = 0; marker < markers.size(); ++marker) {
            int cooccurring_molecules = 0;
            for (const auto& molecule : molecules) {
                if (molecule.targets[target] == Allele::alternate && marker_present(molecule, marker)
                    && molecule.links_target(target, markers[marker].position)) {
                    ++cooccurring_molecules;
                }
            }
            if (cooccurring_molecules >= minimum_marker_support) anchors[target].push_back({marker, cooccurring_molecules});
        }
    }

    struct Edge { std::size_t marker{}; int support{}; };
    std::vector<std::vector<Edge>> graph(markers.size());
    for (std::size_t first = 0; first < markers.size(); ++first) {
        check_cancel();
        for (std::size_t second = first + 1; second < markers.size(); ++second) {
            int cooccurring_molecules = 0;
            for (const auto& molecule : molecules) {
                if (marker_present(molecule, first) && marker_present(molecule, second)
                    && molecule.links_markers(markers[first].position, markers[second].position)) ++cooccurring_molecules;
            }
            if (cooccurring_molecules < minimum_marker_support) continue;
            graph[first].push_back({second, cooccurring_molecules});
            graph[second].push_back({first, cooccurring_molecules});
        }
    }

    const auto find_rare_path = [&](const std::size_t start, const std::size_t finish) {
        struct PathResult { bool found{}; std::vector<std::size_t> markers; };
        PathResult result;
        std::vector<int> parent(markers.size(), -1);
        std::queue<std::size_t> pending;
        parent[start] = static_cast<int>(start);
        pending.push(start);
        while (!pending.empty() && parent[finish] < 0) {
            const auto current = pending.front();
            pending.pop();
            for (const auto& edge : graph[current]) {
                if (parent[edge.marker] >= 0) continue;
                parent[edge.marker] = static_cast<int>(current);
                pending.push(edge.marker);
            }
        }
        if (parent[finish] < 0) return result;
        result.found = true;
        for (auto current = finish;; current = static_cast<std::size_t>(parent[current])) {
            result.markers.push_back(current);
            if (current == start) break;
        }
        std::reverse(result.markers.begin(), result.markers.end());
        return result;
    };

    struct CommonMarker {
        std::int64_t position{};
        char allele[2]{};
    };
    std::vector<CommonMarker> common_markers;
    for (const auto& [position, counts] : site_counts) {
        std::vector<std::pair<char, int>> supported;
        int total = 0;
        for (const auto& [base, count] : counts) {
            total += count;
            if (count >= minimum_marker_support) supported.emplace_back(base, count);
        }
        if (supported.size() != 2 || total == 0) continue;
        std::sort(supported.begin(), supported.end(), [](const auto& left, const auto& right) {
            return left.second != right.second ? left.second > right.second : left.first < right.first;
        });
        const auto minor_fraction = static_cast<double>(supported[1].second) / static_cast<double>(total);
        if (minor_fraction < minimum_common_marker_fraction
            || site_strands[position][supported[0].first] != 3
            || site_strands[position][supported[1].first] != 3) continue;
        common_markers.push_back({position, {supported[0].first, supported[1].first}});
    }
    const auto common_marker_allele = [&](const MoleculeObservations& molecule, const std::size_t marker) {
        const auto base = molecule.bases.find(common_markers[marker].position);
        if (base == molecule.bases.end()) return -1;
        if (base->second == common_markers[marker].allele[0]) return 0;
        if (base->second == common_markers[marker].allele[1]) return 1;
        return -1;
    };
    struct CommonAnchor { std::size_t marker{}; int allele{}; int support{}; int conflict{}; };
    std::vector<std::vector<CommonAnchor>> common_anchors(resolved.size());
    for (std::size_t target = 0; target < resolved.size(); ++target) {
        check_cancel();
        for (std::size_t marker = 0; marker < common_markers.size(); ++marker) {
            int counts[2]{};
            for (const auto& molecule : molecules) {
                if (molecule.targets[target] != Allele::alternate) continue;
                const auto allele = common_marker_allele(molecule, marker);
                if (allele >= 0 && molecule.links_target(target, common_markers[marker].position)) ++counts[allele];
            }
            const int selected = counts[1] > counts[0] ? 1 : 0;
            const int support = counts[selected];
            const int conflict = counts[1 - selected];
            const int informative = support + conflict;
            if (support >= minimum_marker_support && informative > 0
                && static_cast<double>(conflict) / static_cast<double>(informative)
                    <= filters.maximum_phasing_conflict_fraction) {
                common_anchors[target].push_back({marker, selected, support, conflict});
            }
        }
    }
    struct CommonEdge { std::size_t marker{}; int parity{}; };
    std::vector<std::vector<CommonEdge>> common_graph(common_markers.size());
    for (std::size_t first = 0; first < common_markers.size(); ++first) {
        check_cancel();
        for (std::size_t second = first + 1; second < common_markers.size(); ++second) {
            int counts[2][2]{};
            for (const auto& molecule : molecules) {
                const auto left = common_marker_allele(molecule, first);
                const auto right = common_marker_allele(molecule, second);
                if (left >= 0 && right >= 0
                    && molecule.links_markers(common_markers[first].position, common_markers[second].position)) ++counts[left][right];
            }
            const int diagonal = counts[0][0] + counts[1][1];
            const int off_diagonal = counts[0][1] + counts[1][0];
            const int informative = diagonal + off_diagonal;
            if (informative == 0) continue;
            int parity = -1;
            if (counts[0][0] >= minimum_marker_support && counts[1][1] >= minimum_marker_support
                && static_cast<double>(off_diagonal) / static_cast<double>(informative)
                    <= filters.maximum_phasing_conflict_fraction) parity = 0;
            if (counts[0][1] >= minimum_marker_support && counts[1][0] >= minimum_marker_support
                && static_cast<double>(diagonal) / static_cast<double>(informative)
                    <= filters.maximum_phasing_conflict_fraction) parity = parity < 0 ? 1 : -1;
            if (parity < 0) continue;
            common_graph[first].push_back({second, parity});
            common_graph[second].push_back({first, parity});
        }
    }
    const auto find_common_path = [&](const std::size_t start, const std::size_t finish) {
        struct PathResult { bool found{}; bool conflicted{}; int parity{}; std::vector<std::size_t> markers; };
        PathResult result;
        std::vector<int> parent(common_markers.size(), -1);
        std::vector<int> parity(common_markers.size(), -1);
        std::queue<std::size_t> pending;
        parent[start] = static_cast<int>(start);
        parity[start] = 0;
        pending.push(start);
        while (!pending.empty()) {
            const auto current = pending.front();
            pending.pop();
            for (const auto& edge : common_graph[current]) {
                const int expected = parity[current] ^ edge.parity;
                if (parity[edge.marker] >= 0) {
                    if (parity[edge.marker] != expected) result.conflicted = true;
                    continue;
                }
                parent[edge.marker] = static_cast<int>(current);
                parity[edge.marker] = expected;
                pending.push(edge.marker);
            }
        }
        if (parity[finish] < 0) return result;
        result.found = true;
        result.parity = parity[finish];
        for (auto current = finish;; current = static_cast<std::size_t>(parent[current])) {
            result.markers.push_back(current);
            if (current == start) break;
        }
        std::reverse(result.markers.begin(), result.markers.end());
        return result;
    };

    std::vector<DevLocalPhaseEvidence> results;
    const auto molecule_label = selected_tag.empty() ? "paired fragments by read name" : selected_tag;
    for (std::size_t first = 0; first < resolved.size(); ++first) {
        for (std::size_t second = first + 1; second < resolved.size(); ++second) {
            DevLocalPhaseEvidence evidence;
            evidence.first = submitted.at(target_key(resolved[first]));
            evidence.second = submitted.at(target_key(resolved[second]));
            evidence.gene = resolved[first].gene.empty() ? resolved[second].gene : resolved[first].gene;
            evidence.discovered_snps = static_cast<int>(markers.size());
            evidence.common_snps = static_cast<int>(common_markers.size());
            evidence.molecule_tag_used = molecule_label + (!selected_tag.empty() && used_fragment_fallback ? " + pair fallback" : "");
            evidence.reads_missing_molecule_tag = reads_missing_tag;
            if (resolved[first].contig != resolved[second].contig) {
                evidence.reason = "The variants are on different contigs.";
                results.push_back(std::move(evidence));
                continue;
            }
            evidence.genomic_distance = std::abs(resolved[first].position - resolved[second].position);
            int cis_chains = 0;
            std::vector<std::size_t> best_path;
            for (const auto& left : anchors[first]) {
                for (const auto& right : anchors[second]) {
                    const auto path = find_rare_path(left.marker, right.marker);
                    if (!path.found) continue;
                    ++cis_chains;
                    if (best_path.empty() || path.markers.size() < best_path.size()) {
                        best_path = path.markers;
                    }
                }
            }
            int trans_chains = 0;
            int same_haplotype_common_chains = 0;
            int conflicted_common_chains = 0;
            std::vector<std::size_t> best_common_path;
            int best_common_first_allele = 0;
            for (const auto& left : common_anchors[first]) {
                for (const auto& right : common_anchors[second]) {
                    const auto path = find_common_path(left.marker, right.marker);
                    if (!path.found) continue;
                    if (path.conflicted) {
                        ++conflicted_common_chains;
                        continue;
                    }
                    if ((left.allele ^ path.parity) != right.allele) ++trans_chains;
                    else ++same_haplotype_common_chains;
                    if (best_common_path.empty() || path.markers.size() < best_common_path.size()) {
                        best_common_path = path.markers;
                        best_common_first_allele = left.allele;
                    }
                }
            }
            if (cis_chains > 0 && trans_chains == 0) {
                evidence.classification = DevLocalPhaseClassification::cis;
                evidence.supporting_chains = cis_chains;
            } else if (trans_chains > 0 && cis_chains == 0 && same_haplotype_common_chains == 0
                && conflicted_common_chains == 0) {
                evidence.classification = DevLocalPhaseClassification::trans;
                evidence.supporting_chains = trans_chains;
            } else {
                evidence.supporting_chains = std::max(cis_chains, trans_chains);
            }
            // Molecules that carry both variants outrank any chain of markers.
            std::string contradiction;
            if (evidence.classification != DevLocalPhaseClassification::unresolved) {
                check_cancel();
                const auto direct = phase_pair(resolved[first], resolved[second], filters);
                const auto& counts = direct.counts;
                const bool direct_cis = counts.alternate_alternate >= filters.minimum_phasing_support
                    && counts.trans_conflict_fraction() > filters.maximum_phasing_conflict_fraction;
                const bool marker_cis = evidence.classification == DevLocalPhaseClassification::cis;
                if (marker_cis ? direct.classification == PhaseClassification::trans : direct_cis) {
                    contradiction = std::string("The markers suggest ") + (marker_cis ? "cis" : "trans")
                        + ", but molecules that cover both variants contradict this (AB=" + std::to_string(counts.alternate_alternate)
                        + ", Ab=" + std::to_string(counts.alternate_reference) + ", aB=" + std::to_string(counts.reference_alternate)
                        + "), so local phase is not called.";
                    evidence.classification = DevLocalPhaseClassification::unresolved;
                }
            }
            if (!contradiction.empty()) {
                evidence.reason = contradiction;
            } else if (evidence.classification == DevLocalPhaseClassification::unresolved) {
                if (cis_chains > 0 && trans_chains > 0) {
                    evidence.reason = "High-confidence rare-marker cis evidence conflicts with common-marker trans evidence.";
                } else if (trans_chains > 0 && (same_haplotype_common_chains > 0 || conflicted_common_chains > 0)) {
                    evidence.reason = "Common-marker haplotype evidence is internally inconsistent, so trans is not called.";
                } else if (markers.empty() && common_markers.empty()) {
                    evidence.reason = "No high-confidence rare or common marker passed the molecule, frequency, quality, strand, and biallelic-site filters; sparse or amplicon-limited coverage may also prevent local phasing.";
                } else if (!markers.empty() && (anchors[first].empty() || anchors[second].empty())) {
                    evidence.reason = "High-confidence rare markers were found, but one or both pathogenic ALT alleles lacked repeated positive co-occurrence with a marker.";
                } else if (!common_markers.empty()
                    && (common_anchors[first].empty() || common_anchors[second].empty())) {
                    evidence.reason = "High-confidence common markers were found, but both pathogenic ALT groups were not specifically anchored to marker alleles.";
                } else {
                    evidence.reason = "The available marker evidence did not positively connect both ALT alleles in cis or place them on opposite common-marker haplotypes.";
                }
            } else if (evidence.classification == DevLocalPhaseClassification::cis) {
                evidence.reason = "Both pathogenic ALT alleles connect through repeated positive co-occurrence with the same chain of high-confidence rare markers; this supports cis linkage.";
            } else {
                evidence.reason = "The pathogenic ALT groups specifically anchor to opposite alleles of a supported common-marker haplotype chain; this supports trans phase.";
            }
            if (evidence.classification == DevLocalPhaseClassification::cis && !best_path.empty()) {
                std::ostringstream description;
                for (std::size_t index = 0; index < best_path.size(); ++index) {
                    const auto marker = best_path[index];
                    evidence.chain_positions.push_back(markers[marker].position);
                    if (index > 0) description << " -> ";
                    description << resolved[first].contig << ':' << (markers[marker].position + 1)
                                << markers[marker].rare_allele;
                }
                evidence.chain_description = description.str();
            } else if (evidence.classification == DevLocalPhaseClassification::trans && !best_common_path.empty()) {
                std::ostringstream description;
                int allele = best_common_first_allele;
                for (std::size_t index = 0; index < best_common_path.size(); ++index) {
                    const auto marker = best_common_path[index];
                    evidence.chain_positions.push_back(common_markers[marker].position);
                    if (index > 0) {
                        const auto previous = best_common_path[index - 1];
                        const auto edge = std::find_if(common_graph[previous].begin(), common_graph[previous].end(), [&](const auto& item) {
                            return item.marker == marker;
                        });
                        if (edge != common_graph[previous].end()) allele ^= edge->parity;
                        description << " -> ";
                    }
                    description << resolved[first].contig << ':' << (common_markers[marker].position + 1)
                                << common_markers[marker].allele[allele];
                }
                evidence.chain_description = description.str();
            }
            results.push_back(std::move(evidence));
        }
    }
    return results;
}

PileupData EvidenceEngine::pileup(const VariantQuery& query, const FilterSettings& filters, const std::int64_t padding) const {
    validate_filters(filters);
    validate_variant_shape(query);
    if (padding < 0 || padding > 1000) throw std::invalid_argument("Pileup padding must be between 0 and 1,000 bases.");
    PileupData data;
    data.query = query;
    const auto alignment_contig = resolve_contig(reader_->sequences(), query.contig);
    if (!alignment_contig) throw std::invalid_argument("Pileup contig is not present in the alignment header: " + query.contig);
    data.query.contig = *alignment_contig;
    data.interval = data.query.query_window(padding);
    data.minimum_base_quality = filters.minimum_base_quality;
    const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
        return item.name == *alignment_contig;
    });
    if (query.position + static_cast<std::int64_t>(query.reference.size()) > sequence->length) {
        throw std::invalid_argument("Pileup variant is outside the contig bounds.");
    }
    data.interval.end = std::min(data.interval.end, sequence->length);
    if (reference_) {
        const auto reference_contig = resolve_contig(reference_->sequences(), query.contig);
        if (!reference_contig) throw std::invalid_argument("Pileup contig is not present in the configured reference: " + query.contig);
        auto reference_interval = data.interval;
        reference_interval.contig = *reference_contig;
        data.reference_bases = reference_->get(reference_interval);
        data.has_reference = true;
    }
    constexpr std::size_t maximum_display_alignments = 5000;
    for (const auto& alignment : reader_->get(data.interval)) {
        if (!include_alignment(alignment, filters)) continue;
        ++data.total_alignments;
        if (data.alignments.size() < maximum_display_alignments) data.alignments.push_back(alignment);
    }
    data.truncated = data.total_alignments > data.alignments.size();
    return data;
}

BaseCountWindow EvidenceEngine::base_counts(
    const std::string& contig, const std::int64_t start, const std::int64_t end, const FilterSettings& filters) const {
    validate_filters(filters);
    if (start < 0 || end <= start) throw std::invalid_argument("Base-count window must have a positive length.");
    if (end - start > maximum_base_count_window) {
        throw std::invalid_argument("Base-count window must not exceed "
            + std::to_string(maximum_base_count_window) + " bases.");
    }
    const auto alignment_contig = resolve_contig(reader_->sequences(), contig);
    if (!alignment_contig) throw std::invalid_argument("Contig is not present in the alignment header: " + contig);
    const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
        return item.name == *alignment_contig;
    });
    if (start >= sequence->length) throw std::invalid_argument("Base-count window is outside the contig bounds.");

    auto window = empty_count_window(*alignment_contig, start, std::min(end, sequence->length));
    const igv::GenomicInterval interval{window.contig, window.start, window.end};
    for (const auto& alignment : reader_->get(interval)) {
        if (include_alignment(alignment, filters)) tally_alignment(window, alignment, filters.minimum_base_quality);
    }
    return window;
}

AlignmentView EvidenceEngine::alignment_view(
    const std::string& contig, const std::int64_t start, const std::int64_t end, const FilterSettings& filters) const {
    validate_filters(filters);
    if (start < 0 || end <= start) throw std::invalid_argument("View window must have a positive length.");
    if (end - start > maximum_alignment_view_window) {
        throw std::invalid_argument("View window must not exceed "
            + std::to_string(maximum_alignment_view_window) + " bases.");
    }
    const auto alignment_contig = resolve_contig(reader_->sequences(), contig);
    if (!alignment_contig) throw std::invalid_argument("Contig is not present in the alignment header: " + contig);
    const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
        return item.name == *alignment_contig;
    });
    if (start >= sequence->length) throw std::invalid_argument("View window is outside the contig bounds.");

    AlignmentView view;
    view.contig = *alignment_contig;
    view.start = start;
    view.end = std::min(end, sequence->length);
    view.coverage = empty_count_window(view.contig, view.start, view.end);
    view.filtered = empty_count_window(view.contig, view.start, view.end);
    auto records = reader_->get({view.contig, view.start, view.end});
    for (auto& alignment : records) {
        if (include_alignment(alignment, filters)) tally_alignment(view.filtered, alignment, filters.minimum_base_quality);
        if ((alignment.flags & (flag_unmapped | flag_qc_fail)) != 0) continue;
        if (!filters.include_duplicates && (alignment.flags & flag_duplicate) != 0) continue;
        tally_alignment(view.coverage, alignment, 0);
        ++view.total_alignments;
        if (view.alignments.size() < maximum_view_alignments) {
            alignment.raw_record.clear();
            alignment.raw_record.shrink_to_fit();
            view.alignments.push_back(std::move(alignment));
        }
    }
    view.truncated = view.total_alignments > view.alignments.size();
    return view;
}

const std::vector<igv::SequenceInfo>& EvidenceEngine::sequences() const noexcept { return reader_->sequences(); }

std::optional<std::string> resolve_contig_name(
    const std::vector<igv::SequenceInfo>& sequences, const std::string& requested) {
    return resolve_contig(sequences, requested);
}

BatchEvidence EvidenceEngine::evaluate(const std::vector<Query>& queries, const FilterSettings& filters) const {
    validate_filters(filters);
    BatchEvidence batch;
    for (const auto& query : queries) {
        try {
            auto resolved_query = query;
            auto* region = std::get_if<RegionQuery>(&resolved_query);
            if (!region) validate_variant_shape(std::get<VariantQuery>(resolved_query));
            else region->interval.validate();
            const auto requested_contig = region ? region->interval.contig : std::get<VariantQuery>(resolved_query).contig;
            const auto alignment_contig = resolve_contig(reader_->sequences(), requested_contig);
            if (!alignment_contig) throw std::runtime_error("contig is not present in the alignment header: " + requested_contig);
            if (region) region->interval.contig = *alignment_contig;
            else std::get<VariantQuery>(resolved_query).contig = *alignment_contig;
            const auto interval = region ? region->interval : std::get<VariantQuery>(resolved_query).query_window(0);
            const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
                return item.name == interval.contig;
            });
            if (interval.start < 0 || interval.end > sequence->length) throw std::runtime_error("query is outside the contig bounds");

            if (region) {
                if (!reference_) {
                    batch.results.emplace_back(RegionEvidence{*region, "Region scanning requires an indexed hg19 FASTA reference.", {}});
                    continue;
                }
                if (region->interval.end - region->interval.start > 100000) {
                    batch.results.emplace_back(RegionEvidence{*region, "Region is larger than 100 kb. Split it into smaller windows for targeted scanning.", {}});
                    continue;
                }
                const auto reference_contig = resolve_contig(reference_->sequences(), requested_contig);
                if (!reference_contig) throw std::runtime_error("contig is not present in the configured reference: " + requested_contig);
                auto reference_interval = region->interval;
                reference_interval.contig = *reference_contig;
                const auto reference_bases = reference_->get(reference_interval);
                if (reference_bases.size() != static_cast<std::size_t>(region->interval.end - region->interval.start)) {
                    throw std::runtime_error("reference did not return the complete requested region");
                }
                std::map<std::int64_t, std::map<char, int>> alternate_observations;
                const auto alignments = reader_->get(region->interval);
                for (const auto& alignment : alignments) {
                    if (!include_alignment(alignment, filters)) continue;
                    const auto layout = layout_for(alignment);
                    for (const auto& [position, base] : layout.bases) {
                        if (position < region->interval.start || position >= region->interval.end || base.second < filters.minimum_base_quality) continue;
                        const auto offset = static_cast<std::size_t>(position - region->interval.start);
                        const auto reference_base = static_cast<char>(std::toupper(static_cast<unsigned char>(reference_bases[offset])));
                        if (base.first != reference_base && reference_base != 'N' && base.first != 'N' && base.first != '=') ++alternate_observations[position][base.first];
                    }
                }
                RegionEvidence region_evidence{*region, "No candidates met the selected thresholds.", {}};
                constexpr std::size_t maximum_region_candidates = 500;
                bool truncated = false;
                for (const auto& [position, observed] : alternate_observations) {
                    const auto offset = static_cast<std::size_t>(position - region->interval.start);
                    const auto reference_base = static_cast<char>(std::toupper(static_cast<unsigned char>(reference_bases[offset])));
                    for (const auto& [alternate_base, preliminary_count] : observed) {
                        if (preliminary_count < filters.minimum_alternate_reads) continue;
                        auto candidate = evaluate_variant(*reader_, {region->source_text, region->interval.contig, position,
                                                                      std::string(1, reference_base), std::string(1, alternate_base), {}, {}, {}, {}, {}}, filters);
                        if (!candidate.passes_thresholds) continue;
                        if (region_evidence.candidates.size() == maximum_region_candidates) {
                            truncated = true;
                            break;
                        }
                        region_evidence.candidates.push_back(std::move(candidate));
                    }
                    if (truncated) break;
                }
                if (!region_evidence.candidates.empty()) {
                    region_evidence.note = std::to_string(region_evidence.candidates.size()) + " SNV candidate(s) met thresholds";
                    region_evidence.note += truncated ? " (result limit reached)." : ".";
                }
                batch.results.emplace_back(std::move(region_evidence));
                continue;
            }

            const auto& variant = std::get<VariantQuery>(resolved_query);
            if (reference_) {
                const auto reference_contig = resolve_contig(reference_->sequences(), requested_contig);
                if (!reference_contig) throw std::runtime_error("contig is not present in the configured reference: " + requested_contig);
                auto observed_reference = reference_->get({*reference_contig, variant.position,
                    variant.position + static_cast<std::int64_t>(variant.reference.size())});
                std::transform(observed_reference.begin(), observed_reference.end(), observed_reference.begin(), [](unsigned char base) {
                    return static_cast<char>(std::toupper(base));
                });
                if (observed_reference != variant.reference) {
                    throw std::runtime_error("query REF allele does not match the configured reference (observed " + observed_reference + ")");
                }
            }
            auto evidence = evaluate_variant(*reader_, trimmed_alleles(variant), filters);
            evidence.query = variant;
            batch.results.emplace_back(std::move(evidence));
        } catch (const std::exception& error) {
            const auto source = std::visit([](const auto& item) { return item.source_text; }, query);
            batch.errors.push_back(source + ": " + error.what());
        }
    }
    return batch;
}

}  // namespace bamseek
