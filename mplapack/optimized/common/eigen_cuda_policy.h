#pragma once
#include <cstdlib>
#include <cstddef>
#include <cstring>
#include <type_traits>
#include "lapack_cuda_policy.h"

namespace mplapack_eigen_cuda {
#ifdef MPLAPACK_ATTEMPT_NS
inline namespace MPLAPACK_ATTEMPT_NS {
#endif
enum class Routine { steqr=lapack_cuda::steqr, bdsqr=lapack_cuda::bdsqr, sytrd=lapack_cuda::sytrd,
                     gebrd=lapack_cuda::gebrd, qr=lapack_cuda::geqrf, form=lapack_cuda::orgqr };
inline bool globals(const char *ngpus, const char *lapack, bool rotations) {
    const char *g = std::getenv(ngpus), *l = std::getenv(lapack);
    return (!g || !std::strcmp(g,"1")) &&
           (!l || (rotations ? std::strcmp(l,"0") != 0 : !std::strcmp(l,"1")));
}
inline bool eligible(Routine routine, const char *key, const char *minimum, const char *cuda,
                     long long n, long long ncvt = 0, long long nru = 0, long long ncc = 0, bool complex = false) {
    const char *mode = std::getenv(key);
    if (mode && std::strcmp(mode, "1")) return false;
    const bool rotations = routine == Routine::steqr || routine == Routine::bdsqr;
    auto b = lapack_cuda::backend(cuda);
    auto op = static_cast<lapack_cuda::Op>(routine);
    const bool mpfr_trd = b==lapack_cuda::mpfr && op==lapack_cuda::sytrd;
    if ((mpfr_trd || (b==lapack_cuda::mpfr && op==lapack_cuda::gebrd)) && !mode) return false; // minima alone cannot opt in
    long threshold = lapack_cuda::specific(b,op,complex);
    if (threshold == lapack_cuda::absent) {
        if (const char *s = std::getenv(minimum)) {
            if (!mode && rotations && b==lapack_cuda::mpfr && lapack_cuda::threads()>8) return false;
            char *end;
            errno = 0;
            threshold = std::strtol(s, &end, 10);
            if (errno || end == s || *end || threshold < 0) return false;
        } else if (mode) {
            threshold = mpfr_trd ? 33 : b==lapack_cuda::mpfr && op==lapack_cuda::bdsqr ? 512 : rotations ? 2 : 129;
        } else threshold = lapack_cuda::minimum(b,op,complex,lapack_cuda::threads());
    }
    if (!lapack_cuda::meets(n,threshold)) return false;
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

// Defined in cuda_attempt.cpp. Construct after host gates, before resources.
#ifdef MPLAPACK_ATTEMPT_NS
class Attempt {
    bool clean;
    size_t held = 0;
public:
#if defined(MPLAPACK_MPFR_CUDA_HOST_EMULATION) || defined(MPLAPACK_GEMM_CUDA_HOST_EMULATION)
    Attempt() : clean(true) {}
#else
    Attempt();
    ~Attempt();
#endif
    Attempt(const Attempt &) = delete;
    bool ready() const { return clean; }
    bool reserve(size_t host, size_t device = 0, const char *verbose_name = nullptr, size_t limit = size_t(-1));
    bool rotations(size_t n, size_t element, size_t vt, size_t u, size_t c, const char *verbose_name);
};
}
#endif
}
