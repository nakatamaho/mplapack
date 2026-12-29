#pragma once
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <string_view>
#ifndef _WIN32
#include <unistd.h>
#endif
#ifdef __linux__
#include <fcntl.h>
#endif

namespace mplapack_eigen_cuda {
// proc(5): MemAvailable (Linux 3.14+) includes reclaimable cache. Zero
// is a real reading, distinct from an absent or unrepresentable value.
inline std::optional<size_t> parse_memavailable(std::string_view text) noexcept {
    constexpr std::string_view key = "MemAvailable:";
    while (!text.empty()) {
        const auto end = text.find('\n');
        auto line = text.substr(0, end);
        if (line.substr(0, key.size()) == key) {
            line.remove_prefix(key.size());
            auto spaces = [&] {
                while (!line.empty() && (line.front() == ' ' || line.front() == '\t')) line.remove_prefix(1);
            };
            spaces();
            size_t kb;
            auto result = std::from_chars(line.data(), line.data() + line.size(), kb);
            if (result.ec != std::errc{} || kb > SIZE_MAX / 1024) return {};
            line.remove_prefix(result.ptr - line.data());
            if (line.empty() || (line.front() != ' ' && line.front() != '\t')) return {};
            spaces();
            if (line.substr(0, 2) != "kB") return {};
            line.remove_prefix(2);
            spaces();
            if (!line.empty()) return {};
            return kb * 1024;
        }
        if (end == text.npos) break;
        text.remove_prefix(end + 1);
    }
    return {};
}

inline std::optional<size_t> available_host_bytes() noexcept {
#ifdef __linux__
    const int fd = open("/proc/meminfo", O_RDONLY | O_CLOEXEC);
    if (fd >= 0) {
        // MemAvailable is near the top. Ignore any partial final line.
        char buf[4096];
        const auto count = read(fd, buf, sizeof buf);
        close(fd);
        if (count > 0) {
            std::string_view text(buf, count);
            auto end = text.rfind('\n');
            if (end != text.npos) {
                if (auto bytes = parse_memavailable(text.substr(0, end))) return bytes;
            }
        }
    }
#endif
#ifdef _SC_AVPHYS_PAGES
    const long pages = sysconf(_SC_AVPHYS_PAGES), page = sysconf(_SC_PAGESIZE);
    if (pages > 0 && page > 0 && size_t(pages) <= SIZE_MAX / page) return size_t(pages) * page;
#endif
    return {};
}

inline bool host_fits(size_t need, size_t limit, std::optional<size_t> available,
                      const char *verbose_name = nullptr) noexcept {
    if (available && *available / 2 < limit) limit = *available / 2;
    if (need <= limit) return true;
    if (verbose_name) std::fprintf(stderr, "%s declined: host memory need=%zu limit=%zu bytes\n", verbose_name, need, limit);
    return false;
}
}
