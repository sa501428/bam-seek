#pragma once

#include <cstdint>
#include <string>
#include <string_view>

#include "igv/error.hpp"

namespace igv {

// All public intervals use zero-based, half-open coordinates: [start, end).
struct GenomicInterval {
    std::string contig;
    std::int64_t start{};
    std::int64_t end{};

    void validate() const {
        if (contig.empty()) {
            throw Error(ErrorCode::invalid_argument, "interval contig cannot be empty");
        }
        if (start < 0 || end < start) {
            throw Error(ErrorCode::invalid_argument, "invalid zero-based half-open interval");
        }
    }

    [[nodiscard]] bool overlaps(const GenomicInterval& other) const noexcept {
        return start < end && other.start < other.end &&
               contig == other.contig && start < other.end && other.start < end;
    }
};

enum class Strand : char { unknown = '.', forward = '+', reverse = '-' };

[[nodiscard]] inline Strand parse_strand(std::string_view value) noexcept {
    if (value == "+") return Strand::forward;
    if (value == "-") return Strand::reverse;
    return Strand::unknown;
}

}  // namespace igv

