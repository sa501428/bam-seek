#pragma once

#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "igv/records.hpp"
#include "igv/resource.hpp"

namespace igv {

class Assembly {
public:
    Assembly(std::string id, std::vector<SequenceInfo> sequences, Attributes aliases = {});

    [[nodiscard]] const std::string& id() const noexcept { return id_; }
    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept { return sequences_; }
    [[nodiscard]] std::optional<std::int64_t> length(std::string_view contig) const;
    [[nodiscard]] std::string canonical_name(std::string_view contig) const;

    [[nodiscard]] static Assembly builtin(std::string_view id);
    [[nodiscard]] static Assembly from_chrom_sizes(const Resource& resource, std::string id = {});

private:
    std::string id_;
    std::vector<SequenceInfo> sequences_;
    Attributes aliases_;
};

}  // namespace igv
