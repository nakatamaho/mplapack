// Regression for the QZ iteration budget in Rhgeqz and Chgeqz.
#include <cstdio>
#include <random>
#include <type_traits>
#include <vector>

#include <mpblas.h>
#include <mplapack.h>

template <class T> static bool check(INTEGER n, bool diagonal) {
    constexpr bool is_real = std::is_same_v<T, REAL>;
    const char *name = is_real ? "Rhgeqz" : "Chgeqz";
    std::vector<T> h(n * n, T(0.0)), t(n * n, T(0.0));
    std::vector<T> alpha(n), beta(n), work(n);
    std::vector<REAL> rwork(n);
    if (diagonal) {
        for (INTEGER j = 0; j < n; ++j) {
            h[j + j * n] = castREAL(j + 1);
            t[j + j * n] = 1.0;
        }
    } else {
        // Independent random Hessenberg/triangular blocks keep sweeps local
        // with JOB='E', but share one iteration budget across the whole call.
        std::mt19937 rng(17);
        auto draw = [&]() { return double(rng()) / 2147483648.0 - 1.0; };
        auto sample = [&]() -> T {
            const double re = draw();
            if constexpr (is_real) {
                return T(re);
            } else {
                return T(re, draw());
            }
        };
        const INTEGER block = 8;
        for (INTEGER j = 0; j < n; ++j) {
            for (INTEGER i = j - j % block; i <= j; ++i) {
                h[i + j * n] = sample();
                t[i + j * n] = sample() + T(i == j ? 2.0 : 0.0);
            }
            if (j + 1 < n && (j + 1) % block != 0) {
                h[j + 1 + j * n] = sample();
            }
        }
    }
    INTEGER info = 0;
    T q, z;
    if constexpr (is_real) {
        Rhgeqz("E", "N", "N", n, 1, n, h.data(), n, t.data(), n, alpha.data(), rwork.data(), beta.data(), &q, 1, &z, 1, work.data(), n, info);
    } else {
        Chgeqz("E", "N", "N", n, 1, n, h.data(), n, t.data(), n, alpha.data(), beta.data(), &q, 1, &z, 1, work.data(), n, rwork.data(), info);
    }
    if (info != 0) {
        std::fprintf(stderr, "%s n=%ld: INFO=%ld\n", name, long(n), long(info));
        return false;
    }
    if (diagonal) {
        for (INTEGER j = 0; j < n; ++j) {
            if (alpha[j] != T(castREAL(j + 1)) || beta[j] != T(1.0) || (is_real && rwork[j] != 0.0)) {
                std::fprintf(stderr, "%s: incorrect diagonal eigenvalue %ld\n", name, long(j + 1));
                return false;
            }
        }
    }
    return true;
}

int main() {
    // Each diagonal eigenvalue takes one pass even without a QZ sweep.
    bool ok = check<REAL>(1001, true);
    ok &= check<COMPLEX>(1001, true);
    ok &= check<REAL>(480, false);
    ok &= check<COMPLEX>(320, false);
    return ok ? 0 : 1;
}
