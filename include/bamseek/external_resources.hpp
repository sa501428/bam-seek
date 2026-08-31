#pragma once

#include <bamseek/query.hpp>

#include <string>
#include <vector>

namespace bamseek {

struct ExternalResourceLink {
    std::string provider;
    std::string identifier;
    std::string note;
    std::string url;
    bool enabled = true;
    std::string disabled_reason;
};

// These helpers intentionally accept only a parsed VariantQuery. Implementations
// must never use source_text, which can contain sample or report metadata.
[[nodiscard]] std::string external_variant_identifier(const VariantQuery& query);
[[nodiscard]] std::string grch37_hgvsg(const VariantQuery& query);
[[nodiscard]] std::vector<ExternalResourceLink> external_resource_links(const VariantQuery& query);

}  // namespace bamseek
