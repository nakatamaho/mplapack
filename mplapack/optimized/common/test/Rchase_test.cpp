// Compare both DD words against the unmodified scalar chase, including
// storage outside the active block and leading-dimension padding.
#include <mpblas.h>
#include <mplapack.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef MPLAPACK_USE_RCHASE
#error The scalar oracle must be built without the chase hook
#endif
#include "../Rchase.h"
#define Rlaqr5 scalar_laQR5
#include "../../../reference/Rlaqr5.cpp"
#undef Rlaqr5
#define Rlahqr scalar_laHQR
#include "../../../reference/Rlahqr.cpp"
#undef Rlahqr

// As in mpblas/optimized/common/Rblas_dev_types.h, NaN signs are not
// contractual. Require identical payloads and exact words otherwise,
// including signed zeros and infinities. Check INFO separately.
static bool same(double a, double b) {
    if (std::isnan(a) && std::isnan(b)) {
        a = std::fabs(a);
        b = std::fabs(b);
    }
    return std::memcmp(&a, &b, sizeof(a)) == 0;
}

static int direct() {
    const double tiny = std::numeric_limits<double>::denorm_min();
    const double huge = std::numeric_limits<double>::max();
    const double split = 6.69692879491417e299;
    const REAL pairs[][2] = {
        {REAL(0., -0.), REAL(-0., 0.)}, {REAL(-0., -0.), REAL(0., 0.)},
        {tiny, -tiny}, {REAL(std::numeric_limits<double>::min(), tiny), tiny},
        {REAL(-1., 0x1p-55), REAL(1., -0x1p-56)},
        {std::nextafter(split, 0.), split}, {-split, std::nextafter(split, huge)},
        {huge / 4, huge / 2}, {huge, huge}, {REAL(0.3, 1.e-18), REAL(-0.7, -1.e-17)}
    };
    const REAL v2(1., 0x1p-56), v3(-0.25, 1.e-18);
    const REAL t[] = {REAL(1.25, -1.e-17), REAL(-0.5, 1.e-18), REAL(0.125, -1.e-19)};
    for (int n = 0; n <= 65; ++n) {
        if (n > 17 && (n < 31 || n > 33) && n < 63) continue;
        for (int order : {2, 3}) for (bool left : {false, true}) for (int pad : {0, 5}) {
            const int ld = (left ? order : (n ? n : 1)) + pad;
            const int step = left ? ld : 1, d = left ? 1 : ld;
            for (const auto &pair : pairs) {
                std::vector<REAL> ref(32 + ld * (left ? n : order), REAL(-73., 1.e-17));
                for (int i = 0; i < n; ++i) {
                    REAL *p = ref.data() + 15 + i * step;
                    p[0] = pair[i % 2];
                    p[d] = pair[1 - i % 2];
                    if (order == 3) p[2*d] = pair[0];
                }
                auto got = ref;
                for (int i = 0; i < n; ++i) {
                    REAL *p = ref.data() + 15 + i * step;
                    REAL sum = p[0] + v2 * p[d];
                    if (order == 3) sum = sum + v3 * p[2*d];
                    for (int j = 0; j < order; ++j) p[j*d] = p[j*d] - sum * t[j];
                }
                auto kernel = left ? (order == 2 ? left2 : left3) : (order == 2 ? right2 : right3);
                kernel(n, got.data() + 15, ld, v2, t[0], t[1], v3, t[2]);
                for (size_t i = 0; i < ref.size(); ++i) for (int w = 0; w < 2; ++w) {
                    if (!same(ref[i].x[w], got[i].x[w])) {
                        std::fprintf(stderr, "left=%d order=%d n=%d ld=%d pair=%td index=%zu word=%d: %a vs %a\n",
                                     left, order, n, ld, &pair - pairs, i, w, ref[i].x[w], got[i].x[w]);
                        return 1;
                    }
                }
            }
        }
    }
    return 0;
}

static int matrix(INTEGER n, INTEGER ld, INTEGER ns, int grade) {
    const INTEGER lo = 4, hi = n - 2, kd = 2 * ns;
    std::mt19937_64 gen(539);
    std::uniform_real_distribution<double> randval(-1., 1.);
    std::vector<REAL> input(2 * ld * n);
    for (INTEGER j = 0; j < n; ++j) {
        for (INTEGER i = 0; i < n; ++i) {
            if (i <= j + 1 && !(i == j + 1 && (i == lo - 1 || i == hi)))
                input[i + j * ld] = (REAL(randval(gen)) + REAL(randval(gen)) * 1.e-17) * std::ldexp(1., grade * int(j - n / 2));
            input[ld * n + i + j * ld] = i == j ? 1. : -0.;
        }
    }
    for (int mode = -1; mode <= 2; ++mode) {
        for (int flags = 0; flags < 4; ++flags) {
            const bool wantt = flags & 1, wantz = flags & 2;
            auto run = [&](bool reference, INTEGER &info) {
                auto result = input;
                REAL *h = result.data(), *z = h + ld * n;
                std::vector<REAL> wr(n), wi(n);
                if (mode < 0) {
                    (reference ? scalar_laHQR : Rlahqr)(wantt, wantz, n, lo, hi, h, ld, wr.data(), wi.data(), lo, hi, z, ld, info);
                } else {
                    // Nonfinite entries in Z exercise the direct update without
                    // feeding nonfinite shifts to the convergence tests.
                    if (mode == 0) {
                        z[lo + lo * ld] = std::numeric_limits<double>::infinity();
                        z[lo + 1 + lo * ld] = std::numeric_limits<double>::quiet_NaN();
                    }
                    for (INTEGER i = 0; i < ns; ++i)
                        wr[i] = (i - 2) * 0.125;
                    std::vector<REAL> v(3 * ns), u(kd * kd), wv(n * kd), wh(kd * n);
                    (reference ? scalar_laQR5 : Rlaqr5)(wantt, wantz, mode, n, lo, hi, ns, wr.data(), wi.data(), h, ld, lo, hi, z, ld,
                                                        v.data(), 3, u.data(), kd, n, wv.data(), n, n, wh.data(), kd);
                }
                result.insert(result.end(), wr.begin(), wr.end());
                result.insert(result.end(), wi.begin(), wi.end());
                return result;
            };
            INTEGER expected = 0, actual = 0;
            auto scalar = run(true, expected), opt = run(false, actual);
            if (expected != actual) {
                std::fprintf(stderr, "n=%ld flags=%d INFO %ld vs %ld\n", long(n), flags, long(expected), long(actual));
                return 1;
            }
            for (size_t i = 0; i < scalar.size(); ++i) {
                for (int w = 0; w < 2; ++w) {
                    double a = scalar[i].x[w], b = opt[i].x[w];
                    if (!same(a, b)) {
                        std::fprintf(stderr, "mode %d flags %d index %zu word %d: %a vs %a\n", mode, flags, i, w, a, b);
                        return 1;
                    }
                }
            }
        }
    }
    return 0;
}

int main() {
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    return direct() || matrix(67, 70, 6, 0) || matrix(31, 31, 2, 24) || matrix(42, 47, 4, -16);
}
