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
#include "sytrd_proxy.h"
#include "reduction_trace.h"

namespace {
using namespace trd_test;
constexpr auto key = "MPLAPACK_MPFR_SYTRD_CUDA";
#define REQUIRE(x)                                                                                                     \
    do {                                                                                                               \
        if (!(x)) {                                                                                                    \
            std::fprintf(stderr, "SYTRD failure at %d: %s\n", __LINE__, #x);                                           \
            std::exit(1);                                                                                              \
        }                                                                                                              \
    } while (false)
bool same(mpfr_srcptr a, mpfr_srcptr b) {
    return mpfr_equal_p(a, b) && mpfr_signbit(a) == mpfr_signbit(b) && mpfr_get_prec(a) == mpfr_get_prec(b);
}
bool same(const REAL &a, const REAL &b) { return same(a.get_mpfr_t(), b.get_mpfr_t()); }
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
    INTEGER n, ld, info = -7;
    const char *u;
    std::vector<T> a, tau, w;
    std::vector<REAL> d, e;
    Case(const char *s, INTEGER m, bool zeros = false)
        : n(m), ld(n + 3), u(s), a(n * ld), tau(n, T(-7.)), w(n * 32, T(-7.)), d(n, -7.), e(n, -7.) {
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
        return f(u, n, a.data(), ld, d.data(), e.data(), tau.data(), w.data(), INTEGER(w.size()), info);
    }
    void driver() {
        if constexpr (real)
            call(Rsytrd);
        else
            call(Chetrd);
    }
    bool direct() {
        if constexpr (real)
            return call(Rsytrd_mpfr_cuda);
        else
            return call(Chetrd_mpfr_cuda);
    }
    void check(const Case &b) {
        compare(a, b.a, "A");
        compare(tau, b.tau, "tau");
        compare(d, b.d, "D");
        compare(e, b.e, "E");
    }
    void decline() {
        Case original = *this;
        REQUIRE(!direct());
        check(original);
        compare(w, original.w, "work");
        REQUIRE(info == original.info);
    }
    void test(bool proxy = false) {
        Case ref = *this, prod = *this;
        setenv(key, "0", 1);
        ref.driver();
        REQUIRE(!ref.info);
        setenv(key, "1", 1);
        REQUIRE(prod.direct());
        REQUIRE(!prod.info && same(prod.w[0], ref.w[0]));
        prod.check(ref);
        if (!proxy)
            return;
        Case enabled = *this;
        trace::counts = {};
        enabled.driver();
        REQUIRE(!enabled.info && trace::counts.verifies == 66);
        enabled.check(ref);
        for (Event fault : {allocation, upload, multiply, update, download, none}) {
            Case copy = *this;
            stats = {};
            stats.fault = fault;
            bool used =
                mpfr_trd::instrumented(*u == 'U', n, copy.a.data(), ld, copy.d.data(), copy.e.data(), copy.tau.data());
            REQUIRE(cudaPeekAtLastError() == cudaSuccess);
            REQUIRE(used == (fault == none));
            REQUIRE(stats.injected == !used);
            if (used) {
                REQUIRE(stats.count[allocation] == 1 && stats.count[upload] == 1 && stats.count[multiply] == 64 &&
                        stats.count[update] == 2 && stats.count[download] == 3);
                copy.check(ref);
            } else
                copy.check(*this);
        }
    }
};
template <class T> void suite() {
    for (auto u : {"L", "U"}) {
        Case<T>(u, 33).test();
        Case<T>(u, 65).test(true);
        Case<T>(u, 96, true).test();
        Case<T>(u, 129).test();
    }
    Case<T> a("L", 65);
    unsetenv(key);
    a.decline();
    setenv(key, "1", 1);
    for (auto s : {"MPLAPACK_MPFR_LAPACK_CUDA", "MPLAPACK_MPFR_CUDA", "MPLAPACK_MPFR_CUDA_NGPUS"}) {
        setenv(s, "0", 1);
        a.decline();
        unsetenv(s);
    }
    setenv("MPLAPACK_MPFR_SYTRD_CUDA_MIN", "66", 1);
    a.decline();
    unsetenv("MPLAPACK_MPFR_SYTRD_CUDA_MIN");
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
    small.w.resize(32 * a.n - 1);
    small.decline();
    Case<T> tiny = a;
    // The first Householder vector has |v[2]|<1. Its product with
    // this diagonal element underflows inside the ordered device MV.
    auto &diag = tiny.a[2 + 2 * a.ld];
    if constexpr (std::is_same_v<T, REAL>)
        mpfr_set_ui_2exp(diag.get_mpfr_t(), 1, mpfr_get_emin() - 1, MPFR_RNDN);
    else
        mpfr_set_ui_2exp(mpc_realref(diag.mpc_data()), 1, mpfr_get_emin() - 1, MPFR_RNDN);
    tiny.decline();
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
    if (!__builtin_cpu_supports("bmi2") || !__builtin_cpu_supports("adx")) return 77;
#endif
    if (gmpfrxx_mkII::detail::build_options::enable_fma) return 77;
    int count;
    if (cudaGetDeviceCount(&count) != cudaSuccess || !count)
        return 77;
    mpfrxx::set_default_precision_bits(512);
    mpfrxx::set_default_mpc_precision_bits(512);
    const bool quiet = argc > 1 && !std::strcmp(argv[1], "--quiet");
    setenv("MPLAPACK_MPFR_SYTRD_CUDA_VERBOSE", quiet ? "0" : "1", 1);
    // Exercise both the default mixed panel path and freal below its usual threshold.
    setenv("MPLAPACK_MPFR_CPU_FREAL_MIN", quiet ? "0" : "512", 1);
    suite<REAL>();
    suite<COMPLEX>();
    std::puts("MPFR SYTRD/HETRD passed");
}
