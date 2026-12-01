/*
 * Copyright (c) 2026
 *      Nakata, Maho
 *      All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 * 1. Redistributions of source code must retain the above copyright
 *    notice, this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
 * OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 * HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
 * OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
 * SUCH DAMAGE.
 *
 */

// Smoke test of the dedicated factorizations of the optimized libraries
// (mplapack/optimized/common/{R,C}{getrf,potrf}.cpp): the look-ahead loop
// against the reference routines (*_reference_cpu), bit for bit, info and
// pivots included; MPLAPACK_LAPACK_FAST=1 runs and its info agrees.
// Also compare the plane rotations of Rlasr/Clasr with and without OpenMP.

#include <mpblas.h>
#include <mplapack.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <string>
#include <vector>
#if defined(MPLAPACK_BUILD_WITH_MPFR)
#include "../Rblas_cpu_common.h"
#endif

void Rgetrf_reference_cpu(INTEGER const m, INTEGER const n, REAL *a, INTEGER const lda, INTEGER *ipiv, INTEGER &info);
void Cgetrf_reference_cpu(INTEGER const m, INTEGER const n, COMPLEX *a, INTEGER const lda, INTEGER *ipiv, INTEGER &info);
void Rpotrf_reference_cpu(const char *uplo, INTEGER const n, REAL *a, INTEGER const lda, INTEGER &info);
void Cpotrf_reference_cpu(const char *uplo, INTEGER const n, COMPLEX *a, INTEGER const lda, INTEGER &info);
void Rlasr_reference_cpu(const char *side, const char *pivot, const char *direct, INTEGER m, INTEGER n, REAL *c, REAL *s, REAL *a, INTEGER lda);
void Clasr_reference_cpu(const char *side, const char *pivot, const char *direct, INTEGER m, INTEGER n, REAL *c, REAL *s, COMPLEX *a, INTEGER lda);

namespace {

long failures = 0, checks = 0;
std::mt19937_64 rng(20261023);
double u11() { return std::uniform_real_distribution<double>(-1.0, 1.0)(rng); }
REAL rnd()
{
    REAL x = u11();
    for (int t = 1; t < 6; t++)
        x += REAL(u11() * std::ldexp(1.0, -53 * t));
    return x;
}

bool same(const REAL &a, const REAL &b)
{
#if defined(MPLAPACK_BUILD_WITH_MPFR)
    if (mpfr_nan_p(a.get_mpfr_t()) || mpfr_nan_p(b.get_mpfr_t()))
        return mpfr_nan_p(a.get_mpfr_t()) && mpfr_nan_p(b.get_mpfr_t());
    return mpfr_equal_p(a.get_mpfr_t(), b.get_mpfr_t()) && mpfr_signbit(a.get_mpfr_t()) == mpfr_signbit(b.get_mpfr_t());
#elif defined(MPLAPACK_BUILD_WITH_GMP)
    return mpf_cmp(a.get_mpf_t(), b.get_mpf_t()) == 0;
#elif defined(MPLAPACK_BUILD_WITH_BINARY80)
    // Compare the finite values exactly without reading long double padding.
    return (a == b && std::signbit(a) == std::signbit(b)) || (a != a && b != b);
#elif defined(MPLAPACK_BUILD_WITH_DD) || defined(MPLAPACK_BUILD_WITH_TD) || defined(MPLAPACK_BUILD_WITH_QD)
    return std::memcmp(a.x, b.x, sizeof(a.x)) == 0;
#else
    return std::memcmp(&a, &b, sizeof(REAL)) == 0;
#endif
}
bool same(const COMPLEX &a, const COMPLEX &b) { return same(REAL(a.real()), REAL(b.real())) && same(REAL(a.imag()), REAL(b.imag())); }

template <class T> void compare(const std::string &what, const std::vector<T> &ref, const std::vector<T> &got, INTEGER iref, INTEGER igot, const std::vector<INTEGER> &pref, const std::vector<INTEGER> &pgot)
{
    checks++;
    if (iref != igot || pref != pgot) {
        failures++;
        std::printf("FAIL %s: info %d/%d or pivots differ\n", what.c_str(), (int)iref, (int)igot);
        return;
    }
    for (size_t t = 0; t < ref.size(); t++)
        if (!same(ref[t], got[t])) {
            failures++;
            std::printf("FAIL %s: element %ld differs\n", what.c_str(), (long)t);
            return;
        }
}

template <class T, class Lasr> void check_lasr(const char *name, Lasr lasr, Lasr reference, const std::vector<T> &a, INTEGER m, INTEGER n, INTEGER lda)
{
    for (const char *side : {"L", "R"}) {
        const INTEGER rotations = std::max<INTEGER>(0, (*side == 'L' ? m : n) - 1);
        std::vector<REAL> c(rotations), s(rotations);
        for (INTEGER i = 0; i < rotations; i++) {
            c[i] = i % 5 == 2 ? 1.0 : (i % 2 ? 0.6 : 0.8);
            s[i] = i % 5 == 2 ? 0.0 : (i % 2 ? -0.8 : 0.6);
        }
        for (const char *pivot : {"V", "T", "B"})
            for (const char *direct : {"F", "B"}) {
                std::vector<T> ref(a);
                reference(side, pivot, direct, m, n, c.data(), s.data(), ref.data(), lda);
                for (const char *omp : {"0", "1"}) {
                    setenv("MPLAPACK_BLAS_OMP", omp, 1);
                    std::vector<T> got(a);
                    lasr(side, pivot, direct, m, n, c.data(), s.data(), got.data(), lda);
                    checks++;
                    for (size_t i = 0; i < got.size(); i++) {
                        const bool padding = i % lda >= static_cast<size_t>(m);
                        if (!same(padding ? a[i] : ref[i], got[i])) {
                            failures++;
                            std::printf("FAIL %s %s%s%s %ldx%ld OMP=%s: %s %zu differs\n", name, side, pivot, direct,
                                        (long)m, (long)n, omp, padding ? "padding" : "element", i);
                            break;
                        }
                    }
                }
            }
    }
}

void test_lasr()
{
    // Admit every nontrivial split when two or more OpenMP threads are available.
    setenv("MPLAPACK_BLAS_OMP_MIN", "1", 1);
    const INTEGER sizes[][2] = {{0, 3}, {3, 0}, {1, 1}, {1, 3}, {3, 1}, {2, 2}, {2, 3}, {3, 2}, {7, 9}, {37, 301}, {301, 37}, {200, 200}};
    for (const auto &z : sizes) {
        const INTEGER m = z[0], n = z[1], lda = m + 3;
        std::vector<REAL> a(lda * n);
        std::vector<COMPLEX> b(lda * n);
        for (auto &x : a)
            x = rnd();
        for (auto &x : b)
            x = COMPLEX(rnd(), rnd());
        check_lasr("Rlasr", Rlasr, Rlasr_reference_cpu, a, m, n, lda);
        check_lasr("Clasr", Clasr, Clasr_reference_cpu, b, m, n, lda);
    }
}

#if defined(MPLAPACK_BUILD_WITH_MPFR)
using mplapack_blas::blas_thread_context;

void check_mpc(bool ok, const char *stage)
{
    checks++;
    if (!ok) {
        failures++;
        std::printf("FAIL MPC defaults: %s\n", stage);
    }
}

#ifdef _OPENMP
bool mpc_matches(const mpfrxx::mpc_default_options &expected, bool precision_override, bool rounding_override)
{
    if (!mpfrxx::mpc_defaults_initialized_storage())
        return false;
    const auto got = mpfrxx::default_mpc_options();
    return got.real_precision_bits == expected.real_precision_bits && got.imag_precision_bits == expected.imag_precision_bits &&
           got.real_rounding_mode == expected.real_rounding_mode && got.imag_rounding_mode == expected.imag_rounding_mode &&
           mpfrxx::mpc_precision_override_storage().active == precision_override &&
           mpfrxx::mpc_rounding_override_storage().active == rounding_override;
}
#endif

blas_thread_context test_lazy_mpc_defaults()
{
    const char *names[] = {"MPCXX_DEFAULT_PRECISION_BITS", "MPCXX_DEFAULT_REAL_PRECISION_BITS", "MPCXX_DEFAULT_IMAG_PRECISION_BITS"};
    std::string saved[3];
    bool present[3];
    for (int i = 0; i < 3; i++) {
        const char *value = std::getenv(names[i]);
        present[i] = value != nullptr;
        if (value)
            saved[i] = value;
        unsetenv(names[i]);
    }
    setenv(names[1], "31", 1);

    const bool old_initialized = mpfrxx::mpc_defaults_initialized_storage();
    const auto old_prec = mpfrxx::mpc_precision_override_storage();
    const auto old_rnd = mpfrxx::mpc_rounding_override_storage();
    mpfrxx::mpc_defaults_initialized_storage() = false;
    mpfrxx::clear_mpc_precision_override();
    mpfrxx::clear_mpc_rounding_override();
    const MplapackMpfrPrecisionScope precision(128);
    const blas_thread_context ctx;
    check_mpc(!mpfrxx::mpc_defaults_initialized_storage(), "capture must not initialize MPC");
    {
        const blas_thread_context::scope scope(ctx);
        check_mpc(!mpfrxx::mpc_defaults_initialized_storage(), "scope without a snapshot must not initialize MPC");
    }

    const INTEGER n = 4096;
    std::vector<REAL> x(n, REAL(1)), y(n, REAL(2));
    Raxpy(n, REAL(3), x.data(), 1, y.data(), 1);
    check_mpc(!mpfrxx::mpc_defaults_initialized_storage(), "Raxpy must leave caller MPC defaults uninitialized");
    {
        const MplapackMpfrPrecisionScope later_precision(192);
        const auto mpc = mpfrxx::default_mpc_options();
        check_mpc(mpc.real_precision_bits == 31 && mpc.imag_precision_bits == 192, "first MPC use after Raxpy must give (31,192)");
    }
    mpfrxx::mpc_precision_override_storage() = old_prec;
    mpfrxx::mpc_rounding_override_storage() = old_rnd;
    mpfrxx::mpc_defaults_initialized_storage() = old_initialized;
    for (int i = 0; i < 3; i++) {
        if (present[i])
            setenv(names[i], saved[i].c_str(), 1);
        else
            unsetenv(names[i]);
    }
    return ctx;
}

void test_mpc_thread_scope(const blas_thread_context &no_mpc)
{
#ifdef _OPENMP
    const bool old_initialized = mpfrxx::mpc_defaults_initialized_storage();
    const auto old_prec = mpfrxx::mpc_precision_override_storage();
    const auto old_rnd = mpfrxx::mpc_rounding_override_storage();
    const mpfrxx::mpc_default_options outer_options{31, 47, MPFR_RNDU, MPFR_RNDD};
    const mpfrxx::mpc_default_options inner_options{53, 67, MPFR_RNDZ, MPFR_RNDA};
    mpfrxx::set_default_mpc_precision_bits(31, 47);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDU, MPFR_RNDD);
    const blas_thread_context outer;
    mpfrxx::set_default_mpc_precision_bits(53, 67);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDZ, MPFR_RNDA);
    const blas_thread_context inner;
    mpfrxx::mpc_precision_override_storage() = old_prec;
    mpfrxx::mpc_rounding_override_storage() = old_rnd;
    mpfrxx::mpc_defaults_initialized_storage() = old_initialized;

    bool worker_ran = false, team_has_worker = false;
    const int dynamic = omp_get_dynamic();
    omp_set_dynamic(0);
#pragma omp parallel
    {
        if (omp_get_thread_num() == 0)
            team_has_worker = omp_get_num_threads() > 1;
        else if (omp_get_thread_num() == 1) {
            // This is the only thread updating the test counters in this region.
            worker_ran = true;
            const bool worker_initialized = mpfrxx::mpc_defaults_initialized_storage();
            const auto worker_prec = mpfrxx::mpc_precision_override_storage();
            const auto worker_rnd = mpfrxx::mpc_rounding_override_storage();
            mpfrxx::mpc_defaults_initialized_storage() = false;
            mpfrxx::clear_mpc_precision_override();
            mpfrxx::clear_mpc_rounding_override();
            {
                const blas_thread_context::scope scope(no_mpc);
                check_mpc(!mpfrxx::mpc_defaults_initialized_storage() && !mpfrxx::mpc_precision_override_storage().active &&
                              !mpfrxx::mpc_rounding_override_storage().active, "no snapshot leaves worker MPC untouched");
            }
            check_mpc(!mpfrxx::mpc_defaults_initialized_storage(), "no snapshot leaves worker MPC uninitialized after exit");
            {
                const blas_thread_context::scope scope(outer);
                check_mpc(mpc_matches(outer_options, true, true), "install snapshot on an uninitialized worker");
            }
            check_mpc(!mpfrxx::mpc_defaults_initialized_storage() && !mpfrxx::mpc_precision_override_storage().active &&
                          !mpfrxx::mpc_rounding_override_storage().active, "restore uninitialized worker after snapshot");

            mpfrxx::mpc_defaults_initialized_storage() = true;
            for (bool explicit_defaults : {false, true}) {
                if (explicit_defaults) {
                    mpfrxx::set_default_mpc_precision_bits(79, 91);
                    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDD, MPFR_RNDZ);
                }
                const auto p = mpfrxx::default_precision_bits();
                const auto r = mpfrxx::default_rounding_mode();
                const auto before = explicit_defaults ? mpfrxx::mpc_default_options{79, 91, MPFR_RNDD, MPFR_RNDZ}
                                                      : mpfrxx::mpc_default_options{p, p, r, r};
                check_mpc(mpc_matches(before, explicit_defaults, explicit_defaults), "worker before nested scopes");
                {
                    const blas_thread_context::scope scope(outer);
                    check_mpc(mpc_matches(outer_options, true, true), "worker in outer scope");
                    {
                        const blas_thread_context::scope nested(inner);
                        check_mpc(mpc_matches(inner_options, true, true), "worker in nested scope");
                    }
                    check_mpc(mpc_matches(outer_options, true, true), "worker after nested scope");
                }
                check_mpc(mpc_matches(before, explicit_defaults, explicit_defaults), "worker after outer scope");
            }
            mpfrxx::mpc_precision_override_storage() = worker_prec;
            mpfrxx::mpc_rounding_override_storage() = worker_rnd;
            mpfrxx::mpc_defaults_initialized_storage() = worker_initialized;
        }
    }
    omp_set_dynamic(dynamic);
    if (team_has_worker)
        check_mpc(worker_ran, "a non-caller OpenMP worker must run the scope checks");
    else
        std::puts("SKIP MPC worker scope checks: only one OpenMP thread available");
#else
    (void)no_mpc;
    std::puts("SKIP MPC worker scope checks: OpenMP unavailable");
#endif
}

void test_clasr_mpc_defaults()
{
    // The freal path is disabled in main, and test_lasr forces a low
    // OpenMP threshold before this test runs.
    mpfrxx::initialize_mpc_defaults_for_current_thread();
    const auto old_prec = mpfrxx::mpc_precision_override_storage();
    const auto old_rnd = mpfrxx::mpc_rounding_override_storage();
    const auto old_mpfr_rnd = mpfr_get_default_rounding_mode();
    const MplapackMpfrPrecisionScope precision(128);
    mpfr_set_default_rounding_mode(MPFR_RNDN);
    mpfrxx::set_default_mpc_precision_bits(128, 128);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN, MPFR_RNDN);

    // Keep the input matrix at full precision; only the temporaries in
    // Clasr should see the lower or asymmetric default MPC precision.
    const INTEGER m = 7, n = 9, lda = m + 3;
    std::vector<COMPLEX> a(lda * n);
    for (auto &x : a)
        x = COMPLEX(rnd(), rnd());

    mpfrxx::set_default_mpc_precision_bits(8, 8);
    check_lasr("Clasr MPC precision (8,8)", Clasr, Clasr_reference_cpu, a, m, n, lda);
    mpfrxx::set_default_mpc_precision_bits(24, 40);
    check_lasr("Clasr MPC precision (24,40)", Clasr, Clasr_reference_cpu, a, m, n, lda);
    mpfrxx::set_default_mpc_precision_bits(128, 128);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDU, MPFR_RNDU);
    check_lasr("Clasr MPC rounding RNDU", Clasr, Clasr_reference_cpu, a, m, n, lda);

    mpfrxx::mpc_rounding_override_storage() = old_rnd;
    mpfrxx::mpc_precision_override_storage() = old_prec;
    mpfr_set_default_rounding_mode(old_mpfr_rnd);
}
#endif

} // namespace

int main()
{
#if defined(MPLAPACK_BUILD_WITH_MPFR)
    // The freal switch is cached on first use. Disable it before any BLAS
    // calls so the MPC-default regression exercises the generic split.
    setenv("MPLAPACK_MPFR_CPU_FREAL", "0", 1);
    test_mpc_thread_scope(test_lazy_mpc_defaults());
#endif
    // the block size of iMlaenv is 64: several blocks, odd sizes
    const long sizes[][2] = {{70, 70}, {200, 130}, {130, 200}, {257, 257}};
    for (int fast = 0; fast < 2; fast++) {
        setenv("MPLAPACK_LAPACK_FAST", fast ? "1" : "0", 1);
        setenv("MPLAPACK_LAPACK_LOOKAHEAD", "2", 1); // the task form at every size
        for (auto &z : sizes) {
            const long m = z[0], n = z[1], lda = m + 3;
            {
                std::vector<REAL> A(lda * n);
                for (auto &x : A)
                    x = rnd();
                if (m > 100)
                    A[5 + 3 * lda] = 0.0; // a zero on the way
                std::vector<REAL> R(A), G(A);
                std::vector<INTEGER> pr(std::min(m, n)), pg(std::min(m, n));
                INTEGER ir = 0, ig = 0;
                Rgetrf_reference_cpu(m, n, R.data(), lda, pr.data(), ir);
                Rgetrf(m, n, G.data(), lda, pg.data(), ig);
                if (!fast)
                    compare("Rgetrf " + std::to_string(m) + "x" + std::to_string(n), R, G, ir, ig, pr, pg);
                else if (ir != ig) {
                    checks++, failures++;
                    std::printf("FAIL Rgetrf fast info\n");
                }
            }
            {
                std::vector<COMPLEX> A(lda * n);
                for (auto &x : A)
                    x = COMPLEX(rnd(), rnd());
                std::vector<COMPLEX> R(A), G(A);
                std::vector<INTEGER> pr(std::min(m, n)), pg(std::min(m, n));
                INTEGER ir = 0, ig = 0;
                Cgetrf_reference_cpu(m, n, R.data(), lda, pr.data(), ir);
                Cgetrf(m, n, G.data(), lda, pg.data(), ig);
                if (!fast)
                    compare("Cgetrf " + std::to_string(m) + "x" + std::to_string(n), R, G, ir, ig, pr, pg);
            }
            if (m != n)
                continue;
            for (const char *uplo : {"U", "L"})
                for (int bad = 0; bad < 2; bad++) {
                    // SPD (bad: not positive definite from row 100 on)
                    std::vector<REAL> A(lda * n);
                    std::vector<COMPLEX> Z(lda * n);
                    for (auto &x : A)
                        x = rnd();
                    for (auto &x : Z)
                        x = COMPLEX(rnd(), rnd());
                    std::vector<REAL> S(lda * n);
                    std::vector<COMPLEX> H(lda * n);
                    for (long j = 0; j < n; j++)
                        for (long i = 0; i < n; i++) {
                            S[i + j * lda] = A[i + j * lda] + A[j + i * lda];
                            H[i + j * lda] = Z[i + j * lda] + conj(Z[j + i * lda]);
                        }
                    for (long i = 0; i < n; i++) {
                        const REAL d = (bad && i >= 100) ? REAL(-1.0) : REAL(2.0 * n);
                        S[i + i * lda] = S[i + i * lda] + d;
                        H[i + i * lda] = COMPLEX(H[i + i * lda].real() + d, REAL(0.0));
                    }
                    std::vector<INTEGER> none;
                    std::vector<REAL> R(S), G(S);
                    INTEGER ir = 0, ig = 0;
                    Rpotrf_reference_cpu(uplo, n, R.data(), lda, ir);
                    Rpotrf(uplo, n, G.data(), lda, ig);
                    if (!fast)
                        compare(std::string("Rpotrf ") + uplo + " " + std::to_string(n) + (bad ? " bad" : ""), R, G, ir, ig, none, none);
                    else if ((ir == 0) != (ig == 0)) {
                        checks++, failures++;
                        std::printf("FAIL Rpotrf fast info %d %d\n", (int)ir, (int)ig);
                    }
                    std::vector<COMPLEX> RC(H), GC(H);
                    ir = ig = 0;
                    Cpotrf_reference_cpu(uplo, n, RC.data(), lda, ir);
                    Cpotrf(uplo, n, GC.data(), lda, ig);
                    if (!fast)
                        compare(std::string("Cpotrf ") + uplo + " " + std::to_string(n) + (bad ? " bad" : ""), RC, GC, ir, ig, none, none);
                }
        }
    }
    test_lasr();
#if defined(MPLAPACK_BUILD_WITH_MPFR)
    test_clasr_mpc_defaults();
#endif
    std::printf("optimized LAPACK: %ld checks, %ld failures\n", checks, failures);
    return failures == 0 ? 0 : 1;
}
