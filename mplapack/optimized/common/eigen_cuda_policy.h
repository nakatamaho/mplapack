#pragma once
#include <cstdlib>
#include <cstddef>
#include <cstring>
#include <cerrno>

namespace mplapack_eigen_cuda {
// Single V100 vs Xeon Gold 5122. Explicit opt-in retains the old minima.
enum class Routine { steqr, bdsqr, sytrd, gebrd, qr };
inline bool globals(const char *ngpus, const char *lapack, bool rotations) {
    const char *g = std::getenv(ngpus), *l = std::getenv(lapack);
    return (!g || !std::strcmp(g,"1")) &&
           (!l || (rotations ? std::strcmp(l,"0") != 0 : !std::strcmp(l,"1")));
}
inline bool eligible(Routine routine, const char *key, const char *minimum, const char *cuda,
                     long long n, long long ncvt = 0, long long nru = 0, long long ncc = 0) {
    const char *mode = std::getenv(key);
    if (mode && std::strcmp(mode, "1")) return false;
    const bool rotations = routine == Routine::steqr || routine == Routine::bdsqr;
    long threshold = mode ? (rotations ? 2 : 129) : (rotations ? 64 : routine == Routine::qr ? 192 : 160);
    if (const char *s = std::getenv(minimum)) {
        char *end;
        errno = 0;
        threshold = std::strtol(s, &end, 10);
        if (errno || end == s || *end || threshold < 0) return false;
    }
    if (n < threshold) return false;
    if (const char *s = std::getenv(cuda))
        if (!std::strcmp(s, "0")) return false;
    // Conservative width heuristic, not a measured crossover.
    // STEQR(V) always rotates n rows, not ldz. BDSQR launches separately
    // for each active matrix: don't amortize a skinny launch against another.
    if (routine == Routine::bdsqr) {
        if (!ncvt && !nru && !ncc) return false;
        const auto width = n < 64 ? n : 64;
        if (!mode && ((ncvt && ncvt < width) || (nru && nru < width) || (ncc && ncc < width))) return false;
    }
    return true;
}

// Defined in the resident rotations CUDA TU. Call only after host gates.
#if defined(MPLAPACK_BUILD_WITH_DD)
#define MPLAPACK_ATTEMPT_NS dd_backend
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define MPLAPACK_ATTEMPT_NS td_backend
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define MPLAPACK_ATTEMPT_NS qd_backend
#endif
#ifdef MPLAPACK_ATTEMPT_NS
inline namespace MPLAPACK_ATTEMPT_NS {
class Attempt {
    bool clean;
    size_t held = 0;
public:
    Attempt();
    Attempt(const Attempt &) = delete;
    ~Attempt();
    bool reserve(size_t host, size_t device = 0);
    bool rotations(size_t n, size_t element, size_t vt, size_t u, size_t c);
};
}
#endif
}
