#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace igv {

struct Resource {
    std::string uri;
    std::optional<std::string> index_uri;
    std::optional<std::string> reference_uri;
    std::optional<std::string> format;
    std::vector<std::pair<std::string, std::string>> http_headers;

    [[nodiscard]] bool remote() const noexcept {
        return uri.starts_with("http://") || uri.starts_with("https://");
    }
};

}  // namespace igv

