// Compile with the regular host compiler: the scalar iteration must see
// exactly the same QD operators and flags as the CPU fallback.
#include "resident_rotations.h"
#include "eigen_cuda_policy.h"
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
#include "resident_steqr.h"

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
#if !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
    return false;
#endif
    if (!compz || (*compz != 'V' && *compz != 'v') || n < 2 || ldz < n || !d || !e || !z || !work ||
        !mplapack_eigen_cuda::eligible(mplapack_eigen_cuda::Routine::steqr, STEQR_ENV "STEQR_CUDA",
                                       STEQR_ENV "STEQR_CUDA_MIN", STEQR_ENV "CUDA", n, 0, 0, 0, std::is_same_v<SteqrElement,COMPLEX>) ||
        std::fegetround() != FE_TONEAREST) return false;
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
    // FTZ, DAZ and SSE rounding control are independent of the x87 mode.
    constexpr unsigned incompatible_mxcsr = (1u << 15) | (1u << 6) | (3u << 13);
    if ((_mm_getcsr() & incompatible_mxcsr) != 0) return false;
#else
    // fegetround alone cannot rule out flushing subnormals.
    return false;
#endif
    if (!mplapack_eigen_cuda::globals(STEQR_ENV "CUDA_NGPUS", STEQR_ENV "LAPACK_CUDA", true)) return false;
    const size_t m = n;
    if (n > INT_MAX || n > std::numeric_limits<INTEGER>::max() / 30 ||
        n > std::numeric_limits<INTEGER>::max() / ldz ||
        size_t(ldz) > PTRDIFF_MAX / sizeof(SteqrElement) / m) return false;
    mplapack_eigen_cuda::Attempt attempt;
    const bool verbose = steqr_flag(STEQR_ENV "STEQR_CUDA_VERBOSE");
    // DD and TD passed the STEQR gate for both real and complex vectors.
    const size_t depth = mplapack_rotations::wave_depth<REAL>(STEQR_ENV "STEQR_CUDA_WAVE", sizeof(REAL) <= 24);
    if (!attempt.rotations(m, sizeof(SteqrElement), 0, m, 0, verbose ? STEQR_STRING(STEQR_PUBLIC_ENTRY) : nullptr, depth)) return false;
    try {
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        auto gpu = mplapack_rotations::make_rows<REAL, SteqrElement>(m, m, depth);
        std::vector<REAL> diag(d, d + n), off(e, e + (n - 1)), scratch(2 * (m - 1));
        std::vector<SteqrElement> shadow(m * m);
        for (size_t j = 0; j < m; ++j) std::copy_n(z + j * ldz, m, shadow.data() + j * m);
        if (!std::all_of(diag.begin(), diag.end(), finite_scalar) || !std::all_of(off.begin(), off.end(), finite_scalar) ||
            !std::all_of(shadow.begin(), shadow.end(), finite_element)) return false;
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
        if (verbose) {
            using Seconds = std::chrono::duration<double>;
            std::fprintf(stderr, STEQR_STRING(STEQR_PUBLIC_ENTRY) " n=%zu sweeps=%zu rotations=%zu upload=%.6f apply=%.6f download=%.6f s\n",
                         m, ctx.sweeps, ctx.rotations, Seconds(uploaded-start).count(),
                         Seconds(applied-uploaded).count(), Seconds(downloaded-applied).count());
        }
        return true;
    } catch (const std::exception &ex) {
        if (verbose)
            std::fprintf(stderr, STEQR_STRING(STEQR_PUBLIC_ENTRY) " declined: %s\n", ex.what());
        return false;
    } catch (...) {
        return false;
    }
}
