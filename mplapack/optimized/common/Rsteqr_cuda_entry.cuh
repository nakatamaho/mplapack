// Compile with the regular host compiler: the scalar iteration must see
// exactly the same QD operators and flags as the CPU fallback.
#include "resident_rotations.h"
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <exception>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
#include <xmmintrin.h>
#endif

namespace {
struct ResidentSteqr {
    mplapack_rotations::Resident<REAL, SteqrElement> &gpu;
    SteqrElement *base;
    std::vector<unsigned char> written;
    std::vector<std::pair<size_t, size_t>> swaps;
    size_t sweeps = 0, rotations = 0;

    void apply(const char *, const char *, const char *direct, INTEGER, INTEGER width,
               REAL *c, REAL *s, SteqrElement *a, INTEGER ld) {
        const size_t first = (a - base) / ld;
        gpu.sweep(first, width, *direct == 'F', c, s);
        // All four sites write exactly these entries of both WORK halves.
        std::fill_n(written.begin() + first, width - 1, 1);
        ++sweeps;
        rotations += width - 1;
    }
    void record(INTEGER, SteqrElement *x, INTEGER, SteqrElement *y, INTEGER) {
        swaps.emplace_back(x - base, y - base);
    }

    // The reference body never reads Z for convergence or sorting. Its only
    // uses for V are the two adapters, bound to this invocation (no TLS).
#ifdef MPLAPACK_STEQR_COMPLEX
#define Csteqr solve
#define Clasr apply
#define Cswap record
#include "../../reference/Csteqr.cpp"
#undef Cswap
#undef Clasr
#undef Csteqr
#else
#define Rsteqr solve
#define Rlasr apply
#define Rswap record
#include "../../reference/Rsteqr.cpp"
#undef Rswap
#undef Rlasr
#undef Rsteqr
#endif
};

bool steqr_flag(const char *key, const char *value = "1") {
    const char *v = std::getenv(key);
    return v && std::strcmp(v, value) == 0;
}
bool finite_scalar(const REAL &x) {
    for (double limb : x.x) if (!std::isfinite(limb)) return false;
    return true;
}
bool finite_element(const SteqrElement &z) {
#ifdef MPLAPACK_STEQR_COMPLEX
    return finite_scalar(z.real()) && finite_scalar(z.imag());
#else
    return finite_scalar(z);
#endif
}
}

bool STEQR_ENTRY(const char *compz, INTEGER n, REAL *d, REAL *e, SteqrElement *z, INTEGER ldz, REAL *work, INTEGER &info) {
#if !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
    return false;
#endif
    if (!compz || (*compz != 'V' && *compz != 'v') || n < 2 || ldz < n || !d || !e || !z || !work ||
        !steqr_flag(STEQR_ENV "STEQR_CUDA") || steqr_flag(STEQR_ENV "LAPACK_CUDA", "0") ||
        std::fegetround() != FE_TONEAREST) return false;
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
    // FTZ, DAZ and SSE rounding control are independent of the x87 mode.
    constexpr unsigned incompatible_mxcsr = (1u << 15) | (1u << 6) | (3u << 13);
    if ((_mm_getcsr() & incompatible_mxcsr) != 0) return false;
#else
    // fegetround alone cannot rule out flushing subnormals.
    return false;
#endif
    if (std::getenv(STEQR_ENV "CUDA_NGPUS") && !steqr_flag(STEQR_ENV "CUDA_NGPUS", "1")) return false;
    if (const char *v = std::getenv(STEQR_ENV "STEQR_CUDA_MIN")) {
        char *end = nullptr;
        const long threshold = std::strtol(v, &end, 10);
        if (end == v || *end || threshold < 0 || n < threshold) return false;
    }
    const size_t m = n;
    if (n > INT_MAX || n > std::numeric_limits<INTEGER>::max() / 30 ||
        n > std::numeric_limits<INTEGER>::max() / ldz ||
        size_t(ldz) > PTRDIFF_MAX / sizeof(SteqrElement) / m) return false;
    try {
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        std::vector<REAL> diag(d, d + n), off(e, e + (n - 1)), scratch(2 * (m - 1));
        std::vector<SteqrElement> shadow(m * m);
        for (size_t j = 0; j < m; ++j) std::copy_n(z + j * ldz, m, shadow.data() + j * m);
        if (!std::all_of(diag.begin(), diag.end(), finite_scalar) || !std::all_of(off.begin(), off.end(), finite_scalar) ||
            !std::all_of(shadow.begin(), shadow.end(), finite_element)) return false;
        auto gpu = mplapack_rotations::make_rows<REAL, SteqrElement>(m, m);
        ResidentSteqr ctx{*gpu, shadow.data(), std::vector<unsigned char>(m - 1), {}};
        gpu->upload(shadow.data());
        const auto uploaded = Clock::now();
        INTEGER result = 0;
        ctx.solve(compz, n, diag.data(), off.data(), shadow.data(), n, scratch.data(), result);
        if (!ctx.sweeps || result < 0) return false;
        gpu->drain();
        const auto applied = Clock::now();
        gpu->download(shadow.data());
        const auto downloaded = Clock::now();
        if (!std::all_of(shadow.begin(), shadow.end(), finite_element)) return false;
        for (const auto &p : ctx.swaps)
            for (size_t i = 0; i < m; ++i)
                std::swap(shadow[p.first + i], shadow[p.second + i]);
#ifdef MPLAPACK_STEQR_TEST_HOOK
        MPLAPACK_STEQR_TEST_HOOK();
        return false;
#endif

        // Commit only after the final sync and replay. Never read caller WORK.
        std::copy_n(diag.data(), m, d);
        std::copy_n(off.data(), m - 1, e);
        for (size_t j = 0; j < m; ++j) std::copy_n(shadow.data() + j * m, m, z + j * ldz);
        for (size_t j = 0; j < m - 1; ++j) if (ctx.written[j]) {
            work[j] = scratch[j];
            work[m - 1 + j] = scratch[m - 1 + j];
        }
        info = result;
        if (steqr_flag(STEQR_ENV "STEQR_CUDA_VERBOSE")) {
            using Seconds = std::chrono::duration<double>;
            std::fprintf(stderr, STEQR_STRING(STEQR_PUBLIC_ENTRY) " n=%zu sweeps=%zu rotations=%zu upload=%.6f apply=%.6f download=%.6f s\n",
                         m, ctx.sweeps, ctx.rotations, Seconds(uploaded-start).count(),
                         Seconds(applied-uploaded).count(), Seconds(downloaded-applied).count());
        }
        return true;
    } catch (const std::exception &ex) {
        if (steqr_flag(STEQR_ENV "STEQR_CUDA_VERBOSE"))
            std::fprintf(stderr, STEQR_STRING(STEQR_PUBLIC_ENTRY) " declined: %s\n", ex.what());
        return false;
    } catch (...) {
        return false;
    }
}
