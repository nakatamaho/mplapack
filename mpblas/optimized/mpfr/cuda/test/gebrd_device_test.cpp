#include <mpblas.h>
#include <mplapack.h>
#include <mpblas_mpfr_cuda.h>
#include <cuda_runtime_api.h>
#include <cstdio>
#include <cstdlib>
#include <cfenv>
#include <cstring>
#include <random>
#include <vector>
#include <type_traits>
#include "reduction_trace.h"

extern "C" void mplapack_mpfr_gebrd_pending() {
    auto &c = trace::counts;
    if (c.fault == trace::pending_error) {
        c.injected = true;
        c.synced = c.released = false;
        throw "pending product";
    }
}

namespace {
using trace::counts;
constexpr auto key = "MPLAPACK_MPFR_GEBRD_CUDA";
#define REQUIRE(x)                                                                                                     \
    do {                                                                                                               \
        if (!(x)) {                                                                                                    \
            std::fprintf(stderr, "GEBRD failure at %d: %s\n", __LINE__, #x);                                           \
            std::exit(1);                                                                                              \
        }                                                                                                              \
    } while (false)
bool same(mpfr_srcptr a, mpfr_srcptr b) {
    return mpfr_equal_p(a, b) && mpfr_signbit(a) == mpfr_signbit(b) && mpfr_get_prec(a) == mpfr_get_prec(b);
}
bool same(const REAL &a, const REAL &b) {
    return same(a.get_mpfr_t(), b.get_mpfr_t());
}
bool same(const COMPLEX &a, const COMPLEX &b) {
    return same(mpc_realref(a.mpc_data()), mpc_realref(b.mpc_data())) &&
           same(mpc_imagref(a.mpc_data()), mpc_imagref(b.mpc_data()));
}
template <class T> void compare(const std::vector<T> &a, const std::vector<T> &b, const char *label) {
    for (size_t j = 0; j < a.size(); j++)
        if (!same(a[j], b[j])) {
            std::fprintf(stderr, "%s mismatch at %zu\n", label, j);
            std::exit(1);
        }
}
void fill(mpfr_ptr x, std::mt19937_64 &r, bool zeros) {
    long t = r();
    if (zeros || t % 9 == 0)
        mpfr_set_zero(x, t < 0 ? -1 : 1);
    else {
        mpfr_set_si(x, t, MPFR_RNDN);
        mpfr_div_ui(x, x, r() | 1, MPFR_RNDN);
    }
}
template <class T> struct Case {
    static constexpr bool real = std::is_same_v<T, REAL>;
    INTEGER m, n, ld, info = -7;
    std::vector<T> a, tau, p, w;
    std::vector<REAL> d, e;
    Case(INTEGER rows, INTEGER cols, bool zeros = false, INTEGER nb = 32)
        : m(rows), n(cols), ld(m + 3), a(n * ld), tau(std::min(m, n), T(-7.)), p(tau), w(nb * (m + n), T(-7.)),
          d(tau.size(), -7.), e(d) {
        std::mt19937_64 r(123);
        for (auto &v : a) {
            if constexpr (real)
                fill(v.get_mpfr_t(), r, zeros);
            else {
                fill(mpc_realref(v.mpc_data()), r, zeros);
                fill(mpc_imagref(v.mpc_data()), r, zeros);
            }
        }
    }
    template <class Fn> auto call(Fn f) {
        return f(m, n, a.data(), ld, d.data(), e.data(), tau.data(), p.data(), w.data(), INTEGER(w.size()), info);
    }
    void driver() {
        if constexpr (real)
            call(Rgebrd);
        else
            call(Cgebrd);
    }
    bool direct() {
        if constexpr (real)
            return call(Rgebrd_mpfr_cuda);
        else
            return call(Cgebrd_mpfr_cuda);
    }
    void check(const Case &b) {
        compare(a, b.a, "A");
        compare(tau, b.tau, "tau");
        compare(p, b.p, "taup");
        compare(w, b.w, "work");
        compare(d, b.d, "D");
        compare(e, b.e, "E");
    }
    void decline() { decline(*this); }
    void decline(Case original) {
        REQUIRE(!direct());
        check(original);
        REQUIRE(info == original.info);
    }
    void test(bool inject = false) {
        Case ref = *this, prod = *this;
        setenv(key, "0", 1);
        ref.driver();
        REQUIRE(!ref.info);
        setenv(key, "1", 1);
        counts = {};
        REQUIRE(prod.direct());
        REQUIRE(!prod.info);
        prod.check(ref);
        int k = std::min(m, n), nb = w.size() / (m + n), panels = (k - 129 + nb) / nb;
        REQUIRE(counts.vectors == 2 * nb * panels);
        REQUIRE(counts.verifies == counts.vectors + 2 * panels);
        REQUIRE(counts.sends == (n + 31) / 32 + counts.vectors + 4 * panels);
        REQUIRE(counts.panels > 0);
        const auto expected = counts;
        if (!inject)
            return;
        for (int fault : {1, 2, 3, 4, trace::sync_error, trace::free_error, trace::pending_error}) {
            if (fault == trace::pending_error && std::getenv("MPLAPACK_MPFR_CUDA_PANEL_OVERLAP")) continue;
            counts = {};
            counts.fault = fault;
            decline();
            REQUIRE(counts.injected && counts.released && cudaPeekAtLastError() == cudaSuccess);
        }
        for (int fault : {0, 3}) {
            Case enabled = *this;
            counts = {};
            counts.fault = fault;
            enabled.driver();
            REQUIRE(!enabled.info && counts.injected == bool(fault));
            if (!fault) {
                REQUIRE(counts.verifies == expected.verifies && counts.vectors == expected.vectors);
                REQUIRE(counts.sends == expected.sends && counts.panels == expected.panels);
            }
            enabled.check(ref);
        }
    }
};
template <class T> void threshold() {
    // 161^2 * 173 < 4800000 < 173^3: pass the preliminary gate only.
    Case<T> a(173, 161), ref = a;
    setenv(key, "0", 1);
    ref.driver();
    setenv(key, "1", 1);
    counts = {};
    a.decline();
    a.driver();
    REQUIRE(!ref.info && !a.info && !counts.sends);
    a.check(ref);
}
template <class T> void suite() {
    Case<T>(129, 129).test();
    Case<T>(173, 161).test(true);
    Case<T>(161, 173).test(true);
    Case<T>(129, 149, true).test();
    Case<T>(149, 129, true).test();
    Case<T>(138, 151, false, 7).test();
    Case<T>(151, 138, false, 7).test();
    Case<T>(128, 161).decline();
    Case<T> a(129, 139);
    unsetenv(key);
    a.decline();
    setenv(key, "1", 1);
    for (auto s : {"MPLAPACK_MPFR_LAPACK_CUDA", "MPLAPACK_MPFR_CUDA", "MPLAPACK_MPFR_CUDA_NGPUS"}) {
        setenv(s, "0", 1);
        a.decline();
        unsetenv(s);
    }
    setenv("MPLAPACK_MPFR_GEBRD_CUDA_MIN", "130", 1);
    a.decline();
    unsetenv("MPLAPACK_MPFR_GEBRD_CUDA_MIN");
    std::fesetround(FE_UPWARD);
    a.decline();
    std::fesetround(FE_TONEAREST);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN, MPFR_RNDZ);
    a.decline();
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN);
    REQUIRE(cudaSetDevice(-1) != cudaSuccess);
    auto prior = cudaPeekAtLastError();
    REQUIRE(prior != cudaSuccess);
    a.decline();
    REQUIRE(cudaGetLastError() == prior);
    Case<T> small = a;
    small.w.resize(std::max(a.m, a.n));
    small.decline();
    Case<T> fallback = small;
    setenv(key, "0", 1);
    small.driver();
    setenv(key, "1", 1);
    counts = {};
    fallback.driver();
    REQUIRE(!fallback.info && !counts.sends);
    fallback.check(small);
    const auto emin = mpfr_get_emin(), emax = mpfr_get_emax();
    REQUIRE(!mpfr_set_emin(-32765) && !mpfr_set_emax(32768));
    a.test();
    Case<T> stale = a;
    REAL h;
    mpfr_set_ui_2exp(h.get_mpfr_t(), 1, -4098, MPFR_RNDN);
    stale.a[1] = T(h);
    Case<T> before = stale; // MPC copies can round in the narrower range.
    REQUIRE(!mpfr_set_emin(-4096) && !mpfr_set_emax(3072));
    counts = {};
    stale.decline(std::move(before));
    REQUIRE(!counts.sends);
    Case<T>(139, 129).test();
    // Last left reflector v=(1,.5,.5,.5,.5), tau=1. Y[33]=h=minpos;
    // the updated row is zero, so the right vector e32 misses Y[33].
    // Only the first trailing GEMM forms .5*h, added to +/-2*h.
    Case<T> gemm(129, 129, true);
    mpfr_set_ui_2exp(h.get_mpfr_t(), 1, -4097, MPFR_RNDN);
    gemm.a[31 + 33 * gemm.ld] = T(h);
    for (int i = 32; i <= 35; ++i) {
        gemm.a[i + 31 * gemm.ld] = T(.5);
        gemm.a[i + 33 * gemm.ld] = T((i % 2 ? -2 : 2) * h);
    }
    counts = {};
    gemm.decline();
    REQUIRE(counts.vectors == 64 && counts.verifies == 65 && !counts.panels);
    Case<T> tiny = a;
    // The first Householder vector has |v[2]|<1. Its product with
    // this matrix element underflows inside the ordered device MV.
    auto &diag = tiny.a[2 + 2 * a.ld];
    diag = T(0.);
    auto underflow = [&] {
        if constexpr (std::is_same_v<T, REAL>)
            mpfr_set_ui_2exp(diag.get_mpfr_t(), 1, mpfr_get_emin() - 1, MPFR_RNDN);
        else
            mpfr_set_ui_2exp(mpc_realref(diag.mpc_data()), 1, mpfr_get_emin() - 1, MPFR_RNDN);
        counts = {};
        tiny.decline();
        REQUIRE(counts.verifies == 1);
    };
    underflow();
    Case<T> cpu = tiny, retry = tiny;
    setenv(key, "0", 1);
    cpu.driver();
    setenv(key, "1", 1);
    retry.driver();
    REQUIRE(!cpu.info && !retry.info);
    retry.check(cpu);
    REQUIRE(!mpfr_set_emin(-1023));
    a.decline(); // CPU freal range guard
    REQUIRE(!mpfr_set_emin(emin) && !mpfr_set_emax(emax));
    underflow();
    Case<T> mixed = a;
    mpfr_prec_round(mixed.d[0].get_mpfr_t(), 256, MPFR_RNDN);
    mixed.decline();
    if constexpr (std::is_same_v<T, REAL>)
        mpfr_prec_round(a.a[1].get_mpfr_t(), 256, MPFR_RNDN);
    else
        mpfr_prec_round(mpc_imagref(a.a[1].mpc_data()), 256, MPFR_RNDN);
    a.decline();
    REQUIRE(cudaGetLastError() == cudaSuccess);
}
} // namespace
int main(int argc, char **argv) {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (!__builtin_cpu_supports("bmi2") || !__builtin_cpu_supports("adx"))
        return 77;
#endif
    if (gmpfrxx_mkII::detail::build_options::enable_fma)
        return 77;
    int count;
    if (cudaGetDeviceCount(&count) != cudaSuccess || !count)
        return 77;
    mpfrxx::set_default_precision_bits(512);
    mpfrxx::set_default_mpc_precision_bits(512);
    if (argc > 1 && !std::strcmp(argv[1], "--threshold")) {
        // The fallback is allowed to offload individual BLAS calls. Disable
        // those separately so transfer counts identify whole-driver dispatch.
        setenv("MPLAPACK_MPFR_CUDA_L3", "0", 1);
        setenv("MPLAPACK_MPFR_CUDA_L12", "0", 1);
        setenv("MPLAPACK_MPFR_CPU_FREAL_MIN", "4800000", 1);
        threshold<REAL>();
        threshold<COMPLEX>();
        return 0;
    }
    const bool quiet = argc > 1 && !std::strcmp(argv[1], "--quiet");
    setenv("MPLAPACK_MPFR_GEBRD_CUDA_VERBOSE", quiet ? "0" : "1", 1);
    // Run with both a nonzero and a zero freal work threshold.
    setenv("MPLAPACK_MPFR_CPU_FREAL_MIN", quiet ? "0" : "512", 1);
    for (bool sequential : {true, false}) {
        if (sequential) setenv("MPLAPACK_MPFR_CUDA_PANEL_OVERLAP", "0", 1);
        else unsetenv("MPLAPACK_MPFR_CUDA_PANEL_OVERLAP");
        suite<REAL>();
        suite<COMPLEX>();
    }
    std::puts("MPFR GEBRD passed");
}
