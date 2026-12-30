#pragma once
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <mutex>
#include <string_view>
#ifndef _WIN32
#include <unistd.h>
#endif
#ifdef __linux__
#include <algorithm>
#include <fcntl.h>
#include <fstream>
#include <sstream>
#include <string>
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

inline std::optional<size_t> free_page_bytes(long pages, long page) noexcept {
    if (pages >= 0 && page > 0 && size_t(pages) <= SIZE_MAX / page) return size_t(pages) * page;
    return {};
}

#ifdef __linux__
inline std::optional<uint64_t> memory_number(const std::string &text) {
    uint64_t value;
    auto end = text.data() + text.size();
    auto r = std::from_chars(text.data(), end, value);
    if (r.ec != std::errc{} || r.ptr != end) return {};
    return value;
}

inline std::optional<uint64_t> memory_file(const std::string &path) {
    std::ifstream in(path);
    std::string line;
    if (!std::getline(in, line)) return {};
    return memory_number(line);
}

inline std::optional<uint64_t> cgroup_headroom(const std::string &dir, bool v2) {
    auto limit = memory_file(dir + (v2 ? "/memory.max" : "/memory.limit_in_bytes"));
    if (!limit) return {}; // Includes v2 "max".
    if (!v2) {
        // v1 reports the signed maximum rounded down to a whole page.
        const long page = sysconf(_SC_PAGESIZE);
        if (page > 0 && *limit >= uint64_t(INT64_MAX / page) * page) return {};
    }
    auto used = memory_file(dir + (v2 ? "/memory.current" : "/memory.usage_in_bytes"));
    if (!used) return {};
    if (v2) {
        // Estimate reclaimable cache by inactive_file, not file (includes shmem).
        std::ifstream stat(dir + "/memory.stat");
        std::string key, value;
        while (stat >> key >> value) {
            if (key != "inactive_file") continue;
            if (auto cache = memory_number(value)) *used -= std::min(*used, *cache);
            break;
        }
    }
    return *limit - std::min(*limit, *used);
}

inline std::string mount_path(std::string path) {
    // mountinfo escapes whitespace and backslashes as octal.
    for (size_t i = 0; i + 3 < path.size(); ++i) {
        if (path[i] != '\\') continue;
        unsigned code;
        auto end = path.data() + i + 4;
        auto r = std::from_chars(path.data() + i + 1, end, code, 8);
        if (r.ec == std::errc{} && r.ptr == end) path.replace(i, 4, 1, char(code));
    }
    return path;
}

struct MemoryGroups {
    std::string unified, memory;
};

inline MemoryGroups memory_groups(std::istream &groups) {
    MemoryGroups paths;
    std::string line;
    while (std::getline(groups, line)) {
        auto first = line.find(':');
        if (first == line.npos) continue;
        auto second = line.find(':', first + 1);
        if (second == line.npos) continue;
        if (line.compare(0, 3, "0::") == 0) paths.unified = line.substr(3);
        else if (("," + line.substr(first + 1, second - first - 1) + ",").find(",memory,") != line.npos)
            paths.memory = line.substr(second + 1);
    }
    return paths;
}

inline std::optional<size_t> clamp_cgroups(std::optional<size_t> available, const std::string &proc_self) {
    std::ifstream groups(proc_self + "/cgroup");
    auto paths = memory_groups(groups);
    bool resolved = paths.memory.empty() && paths.unified.empty();
    std::ifstream mounts(proc_self + "/mountinfo");
    std::string line;
    while (std::getline(mounts, line)) {
        auto sep = line.find(" - cgroup");
        if (sep == line.npos) continue;
        std::istringstream fs(line.substr(sep + 3)), fields(line);
        std::string type, skip, options, root, mount;
        if (!(fs >> type >> skip >> options)) continue;
        bool v2 = type == "cgroup2";
        if (!v2 && (type != "cgroup" || ("," + options + ",").find(",memory,") == line.npos)) continue;
        if (v2 && !paths.memory.empty()) continue; // Memory is on v1.
        auto path = v2 ? paths.unified : paths.memory;
        if (!(fields >> skip >> skip >> skip >> root >> mount)) continue;
        root = mount_path(root);
        auto absolute = [](const std::string &p) {
            return !p.empty() && p.front() == '/' && (p + "/").find("/../") == p.npos;
        };
        if (!absolute(path)) return {};
        if (!absolute(root)) continue;
        mount = mount_path(mount);
        // Strip the bind mount's hierarchy prefix, stopping at the visible root.
        if (root != "/") {
            if (path == root) path.clear();
            else if (path.compare(0, root.size() + 1, root + "/") == 0) path.erase(0, root.size());
            else continue;
        }
        if (path == "/") path.clear();
        if (access((mount + path + "/").c_str(), F_OK) != 0) continue;
        resolved = true;
        for (;;) {
            auto bytes = cgroup_headroom(mount + path, v2);
            if (bytes && *bytes <= SIZE_MAX && (!available || *bytes < *available)) available = size_t(*bytes);
            if (path.empty()) break;
            path.resize(path.rfind('/'));
        }
    }
    return resolved ? available : std::nullopt;
}
#endif

inline std::optional<size_t> system_available_bytes() noexcept {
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
    return free_page_bytes(sysconf(_SC_AVPHYS_PAGES), sysconf(_SC_PAGESIZE));
#else
    return {};
#endif
}

inline std::optional<size_t> available_host_bytes() noexcept {
    auto available = system_available_bytes();
#ifdef __linux__
    try {
        return clamp_cgroups(available, "/proc/self");
    } catch (...) {
        return 0; // Decline on allocation failure during preflight.
    }
#else
    return available;
#endif
}

inline bool host_fits(size_t need, size_t limit, std::optional<size_t> available,
                      const char *verbose_name = nullptr) noexcept {
    if (available && *available / 2 < limit) limit = *available / 2;
    if (need <= limit) return true;
    if (verbose_name) std::fprintf(stderr, "%s declined: host memory need=%zu limit=%zu bytes\n", verbose_name, need, limit);
    return false;
}

class HostBudget {
    std::mutex mutex;
    size_t used = 0;
public:
    template<class Read>
    bool reserve(size_t need, size_t fallback, size_t limit, Read read, const char *name = nullptr) {
        std::lock_guard<std::mutex> lock(mutex);
        auto available = read();
        // Deliberately double-count resident staging: reservations may still be pending.
        const size_t bound = available ? *available / 2 : fallback;
        const size_t remaining = used < bound ? bound - used : 0;
        if (used > bound || !host_fits(need, limit < remaining ? limit : remaining, std::nullopt, name)) return false;
        used += need;
        return true;
    }
    void release(size_t bytes) {
        std::lock_guard<std::mutex> lock(mutex);
        used -= bytes;
    }
};
}
