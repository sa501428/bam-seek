#pragma once

#include <bamseek/query.hpp>
#include <igv/records.hpp>

#include <optional>
#include <string>
#include <vector>

namespace bamseek {

struct DiseasePanelGroup {
    std::string disease;
    std::vector<VariantQuery> variants;
    std::string note;
};

// Fixed GRCh37/hg19 clinical review panel. Repeated hotspots intentionally
// occur in every disease group in which they must be reviewed.
[[nodiscard]] const std::vector<DiseasePanelGroup>& disease_panel_groups();

// Returns the unique genomic alleles that need evidence calculation.
[[nodiscard]] std::vector<VariantQuery> unique_disease_panel_variants();

// Missing chromosomes can be reported per hotspot. A different chromosome
// length invalidates the panel coordinates for the entire BAM.
[[nodiscard]] std::optional<std::string> disease_panel_build_error(const std::vector<igv::SequenceInfo>& sequences);

}  // namespace bamseek
