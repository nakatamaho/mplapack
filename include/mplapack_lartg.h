// Internal scaling thresholds for Rlartg and Clartg.
#ifndef MPLAPACK_LARTG_H
#define MPLAPACK_LARTG_H

#include <mplapack_arithmetic_params.h>

#if !defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_BUILD_WITH_GMP)
#include <cfenv>
#include <optional>
#if defined(__SSE__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 1)
#include <xmmintrin.h>
#endif
#if defined(MPLAPACK_BUILD_WITH_DD) || defined(MPLAPACK_BUILD_WITH_TD) || defined(MPLAPACK_BUILD_WITH_QD)
#include <qd/fpu.h>
#endif

namespace mplapack {
namespace detail {

template <class T> struct LartgLimits {
    T safmin, safmax, rtmin, rtmax2, rtmax4, split_tol;
};

template <class T> const LartgLimits<T> &lartg_limits();

template <> inline const LartgLimits<REAL> &lartg_limits<REAL>() {
    using T = REAL;
    constexpr auto compute = [] {
#if defined(MPLAPACK_BUILD_WITH_DD) || defined(MPLAPACK_BUILD_WITH_TD) || defined(MPLAPACK_BUILD_WITH_QD)
        // A static constructor can precede QD's dynamically initialized
        // _max. Only request the parameters independent of that object.
        ArithmeticParams<T> ap;
        init_scaling_params(ap);
#else
        const auto ap = get_arithmetic_params<T>();
#endif
        const T safmin = ap.safmin, safmax = ap.safmax;
        return LartgLimits<T>{safmin, safmax, sqrt(safmin), sqrt(safmax / 2), sqrt(safmax / 4), sqrt(ap.eps)};
    };
    // Never cache the first caller's rounding, flush-to-zero or x87 settings.
    static const auto limits = [compute]() -> std::optional<LartgLimits<T>> {
        std::fenv_t saved;
        if (std::fegetenv(&saved) != 0)
            return std::nullopt;
#if defined(__SSE__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 1)
        const unsigned int mxcsr = _mm_getcsr();
#endif
        if (std::fesetenv(FE_DFL_ENV) != 0)
            return std::nullopt;
#if defined(__SSE__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 1)
        _mm_setcsr(0x1f80);
#endif
#if defined(MPLAPACK_BUILD_WITH_DD) || defined(MPLAPACK_BUILD_WITH_TD) || defined(MPLAPACK_BUILD_WITH_QD)
        unsigned int cw;
        fpu_fix_start(&cw);
#endif
        const auto result = compute();
        const int status = std::fesetenv(&saved);
#if defined(__SSE__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 1)
        _mm_setcsr(mxcsr);
#endif
        if (status != 0)
            return std::nullopt;
        return result;
    }();
    if (limits)
        return *limits;
    // Without reliable fenv support, recompute per call in the caller's mode.
    thread_local LartgLimits<T> fallback;
    fallback = compute();
    return fallback;
}

} // namespace detail
} // namespace mplapack
#endif
#endif
