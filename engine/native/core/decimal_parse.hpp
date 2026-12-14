#pragma once

#include <charconv>
#include <cmath>
#include <cstddef>
#include <string_view>
#ifdef __APPLE__
#include <cerrno>
#include <cstdlib>
#include <xlocale.h>
#endif

namespace epcsaft::core {

// Ceres reports a decimal prefix. Shifted pressure bounds require the entire token.
inline bool parse_decimal_double(std::string_view text, double& out, bool require_full = false) {
    constexpr std::size_t capacity = 512;  // Fits fixed binary64 decimals and the Ceres tolerance summary.
    if (text.empty() || text.size() >= capacity || text.find('\0') != text.npos) return false;
    const auto magnitude = text.substr(text.front() == '-');
    if (magnitude.empty() || magnitude.find_first_of("0123456789.") != 0 ||
        magnitude.substr(0, 2) == "0x" || magnitude.substr(0, 2) == "0X") return false;
#ifdef __APPLE__
    // Apple libc++ can format doubles on targets where it cannot parse them.
    // Pass null locale_t (Darwin's C locale across all SDKs, including macOS 11 where LC_C_LOCALE is absent).
    char buffer[capacity];
    text.copy(buffer, text.size());
    buffer[text.size()] = '\0';
    char* end = nullptr;
    errno = 0;
    const double value = strtod_l(buffer, &end, static_cast<locale_t>(nullptr));
    if ((errno == ERANGE && value == 0.0) || end == buffer || (require_full && end != buffer + text.size())) return false;
#else
    double value;
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (error != std::errc{} || (require_full && end != text.data() + text.size())) return false;
#endif
    if (!std::isfinite(value)) return false;
    out = value;
    return true;
}

}  // namespace epcsaft::core
