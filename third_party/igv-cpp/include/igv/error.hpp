#pragma once

#include <stdexcept>
#include <string>

namespace igv {

enum class ErrorCode {
    invalid_argument,
    not_found,
    unsupported_format,
    malformed_data,
    missing_index,
    io_error,
};

class Error : public std::runtime_error {
public:
    Error(ErrorCode code, std::string message)
        : std::runtime_error(std::move(message)), code_(code) {}

    [[nodiscard]] ErrorCode code() const noexcept { return code_; }

private:
    ErrorCode code_;
};

}  // namespace igv

