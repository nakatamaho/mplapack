// Stay outside the BMI2/ADX translation unit until the CPU dispatcher's
// actual (cached) eligibility decision, including both MPC defaults.
#include "../openmp/Rfreal_blas.cpp"
#include "steqr_fixed.h"
#include <cfenv>
#include <climits>
#include <cstdio>
#include <exception>
#include <cstdint>
#include <cstring>
#include <limits>

namespace {
bool flag(const char *key, const char *want = "1") {
    const char *s = std::getenv(key);
    return s && !std::strcmp(s, want);
}
template<class Z>
bool attempt(const char *compz, mplapackint n, mpfr_class *d, mpfr_class *e, Z *z,
             mplapackint ld, mpfr_class *work, mplapackint &info) {
    if (!flag("MPLAPACK_MPFR_STEQR_CUDA") || flag("MPLAPACK_MPFR_LAPACK_CUDA", "0") ||
        flag("MPLAPACK_MPFR_CUDA", "0") || !compz || (*compz != 'V' && *compz != 'v') ||
        !d || !e || !z || !work || n < 2 || ld < n || n > INT_MAX ||
        n > std::numeric_limits<mplapackint>::max()/30 ||
        n > std::numeric_limits<mplapackint>::max()/ld || size_t(ld) > PTRDIFF_MAX/sizeof(Z)/size_t(n)) return false;
    if (std::getenv("MPLAPACK_MPFR_CUDA_NGPUS") && !flag("MPLAPACK_MPFR_CUDA_NGPUS")) return false;
    if (const char *s = std::getenv("MPLAPACK_MPFR_STEQR_CUDA_MIN")) {
        char *end = nullptr;
        long threshold = std::strtol(s, &end, 10);
        if (s == end || *end || threshold < 0 || n < threshold) return false;
    }
    if (freal_blas_precision() != 512 || gmpfrxx_mkII::detail::build_options::enable_fma ||
        mpfrxx::default_rounding_mode() != MPFR_RNDN || std::fegetround() != FE_TONEAREST ||
        mpfr_get_emax() != 1073741823L || mpfr_get_emin() != -1073741823L) return false;
    const bool verbose = flag("MPLAPACK_MPFR_STEQR_CUDA_VERBOSE");
    try {
        return frb512::resident(compz, n, d, e, z, ld, work, info, verbose);
    } catch (const std::exception &ex) {
        if (verbose) std::fprintf(stderr, "STEQR MPFR declined: %s\n", ex.what());
        return false;
    } catch (...) { return false; }
}
}
// BDSQR retains MPFR scalar arithmetic. Consult the real CPU dispatcher
// here, not a second copy of its cached environment and ISA tests.
__attribute__((visibility("hidden"))) bool bdsqr_plan(mplapackint n) {
    return n >= 2 && (n >= 512 || std::getenv("MPLAPACK_MPFR_BDSQR_CUDA_MIN")) &&
           freal_blas_env("MPLAPACK_BLAS_BLOCK", 1) == 1 &&
           freal_blas_env("MPLAPACK_MPFR_GEMM_WINOGRAD_CUTOFF", 0) <= 0 &&
           freal_blas_env("MPLAPACK_MPFR_CGEMM_WINOGRAD_CUTOFF", 0) <= 0 &&
           freal_blas_env("MPLAPACK_MPFR_CUDA_WINOGRAD_CUTOFF", 0) <= 0 &&
           !freal_blas_env("MPLAPACK_MPFR_CUDA_FORCE_RUNTIME", 0) &&
           freal_blas_precision() == 512 && mplapack_freal_l12_prec() >= 512 &&
           double(n)*n*n >= mplapack_freal_min_work() &&
           !gmpfrxx_mkII::detail::build_options::enable_fma &&
           mpfrxx::default_rounding_mode() == MPFR_RNDN && std::fegetround() == FE_TONEAREST &&
           mpfr_get_emax() == 1073741823L && mpfr_get_emin() == -1073741823L;
}
bool Rsteqr_mpfr_cuda(const char *c, mplapackint n, mpfr_class *d, mpfr_class *e, mpfr_class *z,
                      mplapackint ld, mpfr_class *w, mplapackint &info) {
    return attempt(c,n,d,e,z,ld,w,info);
}
bool Csteqr_mpfr_cuda(const char *c, mplapackint n, mpfr_class *d, mpfr_class *e, mpc_class *z,
                      mplapackint ld, mpfr_class *w, mplapackint &info) {
    return attempt(c,n,d,e,z,ld,w,info);
}
