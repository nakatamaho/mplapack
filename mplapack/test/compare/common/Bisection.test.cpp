// Regression for Sturm bisection at and near zero with ABSTOL = 2*S.
#include <algorithm>
#include <cstdio>
#include <climits>
#include <mpblas.h>
#include <mplapack.h>

static REAL dot(REAL *x, REAL *y) { return Rdot(2, x, 1, y, 1); }
static COMPLEX dot(COMPLEX *x, COMPLEX *y) { return Cdotc(2, x, 1, y, 1); }

template <class T> static bool eigenpairs(const char *name, REAL sign, INTEGER info, INTEGER m, REAL *w, T *z) {
    const REAL tol = 100 * Rlamch("P");
    bool ok = info == 0 && m == 2;
    for (int j = 0; ok && j < 2; ++j) {
        REAL expected = (j == (sign > 0 ? 1 : 0)) ? REAL(2 * sign) : REAL(0);
        ok = abs(w[j] - expected) <= tol;
        if (!z) continue;
        T *x = z + 2 * j;
        T ax = sign * (x[0] + x[1]);
        for (int i = 0; i < 2; ++i) {
            ok = ok && abs(ax - w[j] * x[i]) <= tol && abs(dot(x, z + 2 * i) - T(i == j ? 1.0 : 0.0)) <= tol;
        }
    }
    if (!ok) std::fprintf(stderr, "%s (%s ones): info=%ld m=%ld\n", name, sign > 0 ? "+" : "-", long(info), long(m));
    return ok;
}

static REAL tiny_entry() {
    REAL t = 0.5;
    for (int i = 0; i < 8; ++i) t *= t;
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
    for (int i = 0; i < 9; ++i) t *= t;
#endif
    return t;
}

static bool intervals() {
    const REAL t = tiny_entry(), piv = Rlamch("S"), eps = Rlamch("P");
    REAL d[] = {-t, t}, e[] = {0, 0}, ab[] = {-1, 0, 0, 1}, c[2], work[2];
    INTEGER nval[] = {1, 1}, nab[4], iw[2], m, info;
    auto refine = [&](INTEGER job, INTEGER count) {
        INTEGER budget = 100000;
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
        // Smallest budget admitting acceleration, even for a zero root.
        budget = 1024 + 80 + castINTEGER(Rlamch("N"));
#endif
        Rlaebz(job, budget, 2, 2, count, 1, 2 * piv, 4 * eps, piv, d, e, e, nval, ab, c, m, nab, work, iw, info);
        return info == 0 && m == (job == 1 ? 2 : count);
    };
    // Two simultaneous one-sided searches, using the vectorized count path.
    if (!refine(1, 2) || !refine(2, 2)) return false;
    for (int j = 0; j < 2; ++j) {
        REAL root = nab[j] == 0 ? REAL(-t) : t;
        if (!(abs(ab[j] / root - 1) <= 8 * eps && abs(ab[j + 2] / root - 1) <= 8 * eps)) return false;
    }
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
    // Both roots stay in the same half for all 1024 ordinary trials.
    // Split a single interval and verify both children by Sturm rank
    // (the converged prefix need not be sorted by eigenvalue).
    d[0] = t;
    d[1] = 3 * t;
    ab[0] = 0;
    ab[2] = 1;
    if (!refine(1, 1)) return false;
    Rlaebz(2, 1104 + castINTEGER(Rlamch("N")), 2, 2, 1, 0, 2 * piv, 4 * eps, piv, d, e, e, nval, ab, c, m, nab, work, iw, info);
    if (info || m != 2 || nab[0] == nab[1]) return false;
    for (int j = 0; j < 2; ++j) {
        INTEGER rank = nab[j];
        if (rank < 0 || rank > 1 || nab[j + 2] != rank + 1) return false;
        if (!(ab[j] < d[rank] && d[rank] <= ab[j + 2] && ab[j + 2] - ab[j] < 4 * eps * ab[j + 2])) return false;
    }
    const int first = nab[0] == 0 ? 0 : 1;
    if (ab[first + 2] > ab[1 - first]) return false;

    // NVAL=0 finishes first, moving ahead of NVAL=1 during compaction.
    // Exact count matches collapse AB.
    nval[1] = 0;
    for (int j = 0; j < 2; ++j) {
        ab[j] = 0;
        ab[j + 2] = 1;
        nab[j] = 0;
        nab[j + 2] = 2;
        c[j] = 0.5;
    }
    if (!refine(3, 2)) return false;
    for (int j = 0; j < 2; ++j) {
        if (nval[j] != j || nab[j] != j || nab[j + 2] != j || ab[j] != ab[j + 2]) return false;
    }
    if (!(0 < ab[0] && ab[0] < t && t <= ab[1] && ab[1] < d[1])) return false;
    nval[0] = 1;
#endif
    // N(x) jumps from 0 to 2 at a repeated zero. No point has count 1,
    // so IJOB=3 must narrow a straddling bracket, not just find a match.
    d[0] = d[1] = 0;
    ab[0] = -1;
    ab[2] = 2;
    nab[0] = 0;
    nab[2] = 2;
    c[0] = 0.5;
    return refine(3, 1) && abs(ab[0]) <= 4 * piv && abs(ab[2]) <= 4 * piv;
}

#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
// Observe the step limits passed by the drivers, not elapsed time.
namespace counted {
static INTEGER limits[4];
template <class... Args> static void Rlaebz(INTEGER job, INTEGER steps, Args &&...args) {
    limits[job] = steps;
    ::Rlaebz(job, steps, args...);
}
#include "../../../reference/Rstebz.cpp"
#include "../../../reference/Rlarrd.cpp"
}

static void precision(INTEGER bits) {
#ifdef MPLAPACK_BUILD_WITH_MPFR
    mpfrxx::set_default_precision_bits(bits);
#else
    gmpxx::set_default_mpf_precision_bits(bits);
#endif
}

static bool step_limits() {
    // Above the old cap, but loose tolerances let both searches exit early.
    precision(100032);
    REAL d[] = {1, 1}, e[] = {1, 0}, g[] = {0, 2, 0, 2}, w[2], err[2], wl, wu, work[8];
    INTEGER m, ns, info, iw[8], ib[2], is[2], ix[2];
    const INTEGER limit = castINTEGER(Rlamch("N")) + 1104;
    counted::Rstebz("I", "B", 2, 0, 0, 1, 1, 1, d, e, m, ns, w, ib, is, work, iw, info);
    if (counted::limits[3] != limit || counted::limits[2] != limit) return false;
    counted::limits[3] = counted::limits[2] = 0;
    counted::Rlarrd("I", "B", 2, 0, 0, 1, 1, g, 2, d, e, e, Rlamch("S"), ns, is, m, w, err, wl, wu, ib, ix, work, iw, info);
    return counted::limits[3] == limit && counted::limits[2] == limit;
}

static bool drivers() {
    precision(256);
    REAL low[16];
    precision(512);
    REAL early[8];
    precision(1024);
    REAL d[] = {1, 1}, e[] = {1, 0}, w[4], tol = 1;
    INTEGER m, ns, info, iw[16], ib[4], is[4], ix[4];
    for (int i = 0; i < 5000; ++i) tol /= 2;
    Rstebz("I", "B", 2, 0, 0, 1, 1, tol, d, e, m, ns, w, ib, is, early, iw, info);
    if (info || m != 1 || abs(w[0]) > tol) return false;

    precision(512);
    const REAL p = Rlamch("P"), s = Rlamch("S");
    REAL t = 1, work[16], err[4], wl, wu;
    for (int i = 0; i < 3000; ++i) t /= 2;
    REAL a[] = {-1, -t, t, 1.7}, g[] = {-1, -1, -t, -t, t, t, 1.7, 1.7}, z[4] = {};
    INTEGER sp[] = {1, 2, 3, 4};
    Rlarrd("I", "B", 4, 0, 0, 3, 3, g, 4 * p, a, z, z, s, 4, sp, m, w, err, wl, wu, ib, ix, low, iw, info);
    if (info || m != 1 || w[0] != t) return false;

    t *= t;
    REAL b[] = {0, t, 1}, h[] = {0, 0, t, t, 1, 1};
    work[8].set_prec(128);
    Rlarrd("I", "B", 3, 0, 0, 1, 1, h, 4 * p, b, z, z, s, 3, sp, m, w, err, wl, wu, ib, ix, work, iw, info);
    if (info || m != 1 || w[0] != 0) return false;
    work[8].set_prec(128);
    Rstebz("I", "B", 3, 0, 0, 1, 1, 2 * s, b, z, m, ns, w, ib, is, work, iw, info);
    if (info || m != 1 || w[0] != 0) return false;

    REAL diag[] = {0, 1}, off[] = {t, 0}, sq[] = {t * t, 0}, bounds[] = {-t, t, 1 - t, 1 + t};
    work[6].set_prec(128);
    work[7].set_prec(1024);
    Rstebz("A", "B", 2, 0, 0, 1, 2, 2 * s, diag, off, m, ns, w, ib, is, work, iw, info);
    if (info || m != 2 || abs(w[0] / sq[0] + 1) > 8 * p || work[7].get_prec() != 1024) return false;
    work[6].set_prec(128);
    Rlarrd("A", "B", 2, 0, 0, 1, 2, bounds, 4 * p, diag, off, sq, s, 1, is, m, w, err, wl, wu, ib, ix, work, iw, info);
    if (info || m != 2 || abs(w[0] / sq[0] + 1) > 8 * p) return false;
#ifdef MPLAPACK_BUILD_WITH_GMP
    // Below the documented RELTOL minimum, this ordinary search still
    // finishes within the budget. Rounding RELTOL up selects block 2.
    const REAL x = 1 << 20;
    REAL close[] = {x + x * p / 4, x, 1.7 * x}, full[12];
    REAL box[] = {close[0], close[0], x, x, close[2], close[2]};
    Rlarrd("I", "B", 3, 0, 0, 2, 2, box, p / 8, close, z, z, s, 3, sp, m, w, err, wl, wu, ib, ix, full, iw, info);
    if (info || m != 1 || w[0] != close[0] || ib[0] != 1) return false;
#endif
    return true;
}

static bool budgets(INTEGER bits) {
    precision(bits);
#ifdef MPLAPACK_BUILD_WITH_MPFR
    REAL extreme;
    mpfr_set_ui_2exp(extreme.mpfr_data(), 1, mpfr_get_emin() - 1, MPFR_RNDN);
#else
    REAL extreme = 1;
    mpf_div_2exp(extreme.mpf_data(), extreme.mpf_data(), LONG_MAX);
#endif
    const REAL eps = Rlamch("P");
    if (Rlamch("N") != bits || extreme <= 0) return false;
    REAL root = REAL(1) / 3, floor = 1;
    for (INTEGER i = 0; i < 1024; ++i) root /= 2;
    for (INTEGER i = 0; i < 1024 + bits; ++i) floor /= 2;
    // Relative convergence just fits. A geometric detour loses it;
    // even evaluating log(extreme) can overflow on GMP.
    for (REAL piv : {floor, Rlamch("S"), extreme}) {
        for (int sign : {-1, 1}) {
            REAL r = sign * root, d[] = {r, r}, e[] = {0, 0}, work[2];
            REAL ab[] = {sign < 0 ? -1 : 0, sign < 0 ? 0 : 1}, c = sign * 0.5;
            INTEGER nval = 1, nab[] = {0, 2}, iw[2], m, info;
            Rlaebz(3, 1024 + bits + 2, 2, 1, 1, 0, 2 * piv, 4 * eps, piv, d, e, e, &nval, ab, &c, m, nab, work, iw, info);
            if (info || m != 1 || nab[0] != 0 || nab[1] != 2 || nval != 1 ||
                !(ab[0] <= r && r - piv <= ab[1] && abs(ab[0] / r - 1) <= 16 * eps && abs(ab[1] / r - 1) <= 16 * eps)) return false;
        }
    }
    // Only one slot: x/16 would split the cluster, but x/2 converges.
    REAL x = 1;
    for (INTEGER i = 0; i < 1024; ++i) x /= 2;
    for (int sign : {-1, 1}) {
        REAL d[] = {sign * x / 32, sign * x / 8}, e[] = {0, 0}, work[2];
        REAL ab[] = {sign < 0 ? -1 : 0, sign < 0 ? 0 : 1}, c;
        INTEGER nval = 0, nab[] = {0, 2}, iw[2], m, info;
        Rlaebz(2, 1024 + bits + 80, 2, 1, 1, 0, 3 * x / 4, 4 * eps, x / 256, d, e, e, &nval, ab, &c, m, nab, work, iw, info);
        if (info || m != 1 || nab[0] != 0 || nab[1] != 2 || ab[sign < 0] != 0 || ab[sign > 0] != sign * x / 2) return false;
    }
#ifdef MPLAPACK_BUILD_WITH_MPFR
    // An endpoint stored in 128 bits stalls a geometric search; ordinary
    // bisection hits the requested count.
    if (bits == 512) {
        REAL piv = x, delta = 1;
        for (int i = 0; i < 301; ++i) piv /= 2;
        for (int i = 0; i < 130; ++i) delta /= 2;
        REAL ab[] = {0, 1 + delta}, c = ab[1] / 2, e[] = {0, 0}, work[2];
        REAL d[] = {x * c, x * c + 2 * piv};
        ab[0].set_prec(128);
        INTEGER nval = 1, nab[] = {0, 2}, iw[2], m, info;
        Rlaebz(3, 1616, 2, 1, 1, 0, 2 * piv, 4 * eps, piv, d, e, e, &nval, ab, &c, m, nab, work, iw, info);
        if (info || m != 1) return false;
    }
#endif
    // Below P the ordinary search must still find the first count-zero
    // point at 2^-1026, even with a full driver budget.
    REAL d[] = {root, root}, e[] = {0, 0}, ab[] = {0, 1}, c = 0.5, work[2];
    INTEGER nval = 0, nab[] = {0, 2}, iw[2], m, info;
    Rlaebz(3, 100000, 2, 1, 1, 0, 2 * extreme, eps / 2, extreme, d, e, e, &nval, ab, &c, m, nab, work, iw, info);
    REAL expected = 1;
    for (int i = 0; i < 1026; ++i) expected /= 2;
    if (info || m != 1 || ab[0] != expected || ab[1] != expected) return false;

#ifdef MPLAPACK_BUILD_WITH_GMP
    // With a low-precision midpoint the same ordinary step is required at P.
    ab[0] = 0;
    ab[1] = 1;
    nab[1] = 2;
    c.set_prec(128);
    c = 0.5;
    Rlaebz(3, bits + 1104, 2, 1, 1, 0, 2 * extreme, eps, extreme, d, e, e, &nval, ab, &c, m, nab, work, iw, info);
    if (info || m != 1 || ab[0] != expected || ab[1] != expected) return false;
    c.set_prec(bits);
#endif
    // At P, exercise the geometric midpoint with the extreme floor.
    ab[0] = 0;
    ab[1] = 1;
    nab[1] = 2;
    c = 0.5;
    Rlaebz(3, 100000, 2, 1, 1, 0, 2 * extreme, eps, extreme, d, e, e, &nval, ab, &c, m, nab, work, iw, info);
    return !info && m == 1 && ab[0] == ab[1] && extreme < ab[0] && ab[0] < expected;
}
#endif

static bool check(REAL sign) {
    const REAL tol = 2 * Rlamch("S");
    REAL d[] = {sign, sign}, e[] = {sign, 0}, w[2], a[4], z[4], rw[256];
    COMPLEX h[4], v[4], cw[256];
    INTEGER m, ns, info, iw[256], ib[2], is[4];
    Rstebz("A", "B", 2, 0, 0, 1, 2, tol, d, e, m, ns, w, ib, is, rw, iw, info);
    if (!eigenpairs<REAL>("Rstebz", sign, info, m, w, nullptr) || ib[0] != 1 || ib[1] != 1) return false;

    auto reset = [&]() {
        std::fill_n(a, 4, sign);
        std::fill_n(h, 4, COMPLEX(sign));
        std::fill_n(z, 4, REAL(0));
        std::fill_n(v, 4, COMPLEX(0.0));
    };
    reset();
    Rsyevx("V", "A", "L", 2, a, 2, 0, 0, 1, 2, tol, m, w, z, 2, rw, 256, iw, is, info);
    bool ok = eigenpairs("Rsyevx", sign, info, m, w, z);
    reset();
    Cheevx("V", "A", "L", 2, h, 2, 0, 0, 1, 2, tol, m, w, v, 2, cw, 256, rw, iw, is, info);
    ok &= eigenpairs("Cheevx", sign, info, m, w, v);
    reset();
    Chpevx("V", "A", "L", 2, h, 0, 0, 1, 2, tol, m, w, v, 2, cw, rw, iw, is, info);
    ok &= eigenpairs("Chpevx", sign, info, m, w, v);
    // RANGE=V forces the bisection/inverse iteration path even on IEEE machines.
    reset();
    Rsyevr("V", "V", "L", 2, a, 2, -3, 3, 1, 2, tol, m, w, z, 2, is, rw, 256, iw, 256, info);
    ok &= eigenpairs("Rsyevr", sign, info, m, w, z);
    reset();
    Cheevr("V", "V", "L", 2, h, 2, -3, 3, 1, 2, tol, m, w, v, 2, is, cw, 256, rw, 256, iw, 256, info);
    ok &= eigenpairs("Cheevr", sign, info, m, w, v);

    // [0 t; t sign] has a small root -sign*t^2 (relative error O(t^2)).
    const REAL t = tiny_entry();
    d[0] = 0;
    e[0] = t;
    Rstebz("A", "B", 2, 0, 0, 1, 2, tol, d, e, m, ns, w, ib, is, rw, iw, info);
    if (!(info == 0 && m == 2 && abs(sign + w[sign > 0 ? 0 : 1] / t / t) <= 20 * Rlamch("P"))) {
        std::fprintf(stderr, "Rstebz tiny root: info=%ld\n", long(info));
        return false;
    }
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
    // Exercise Rlarrd's index search and the subsequent block refinement.
    REAL gers[] = {-t, t, sign - t, sign + t}, e2[] = {t * t, 0}, werr[2], wl, wu;
    INTEGER indexw[2];
    const INTEGER k = sign > 0 ? 1 : 2;
    Rlarrd("I", "B", 2, 0, 0, k, k, gers, 4 * Rlamch("P"), d, e, e2, Rlamch("S"), 1, is, m, w, werr, wl, wu, ib, indexw, rw, iw, info);
    if (!(info == 0 && m == 1 && abs(sign + w[0] / t / t) <= 20 * Rlamch("P"))) {
        std::fprintf(stderr, "Rlarrd tiny root: info=%ld\n", long(info));
        return false;
    }
#endif
    return ok;
}

static bool bidiagonal() {
    // B = [1 1; 0 0]. Check both singular equations and both bases.
    REAL d[] = {1, 0}, e[] = {1, 0}, s[4], z[16] = {}, work[256];
    INTEGER ns, iw[256], info;
    Rbdsvdx("U", "V", "A", 2, d, e, 0, 0, 1, 2, ns, s, z, 4, work, iw, info);
    REAL tol = 100 * Rlamch("P");
    bool ok = info == 0 && ns == 2 && abs(s[0] - sqrt(REAL(2))) <= tol && abs(s[1]) <= tol;
    for (int j = 0; ok && j < 2; ++j) {
        REAL *u = z + 4 * j, *v = u + 2;
        ok = abs(v[0] + v[1] - s[j] * u[0]) <= tol && abs(s[j] * u[1]) <= tol;
        for (int i = 0; i < 2; ++i) {
            REAL delta = i == j ? 1 : 0;
            ok = ok && abs(u[0] - s[j] * v[i]) <= tol && abs(dot(u, z + 4 * i) - delta) <= tol && abs(dot(v, z + 4 * i + 2) - delta) <= tol;
        }
    }
    if (!ok) std::fprintf(stderr, "Rbdsvdx: info=%ld ns=%ld\n", long(info), long(ns));
    return ok;
}

int main() {
#ifdef MPLAPACK_BUILD_WITH_MPFR
    // The compare harness normally restricts MPFR to about 32k exponents.
    mpfrxx::set_default_exponent_range(-1073741823, 1073741823);
#endif
    if (!check(1) || !check(-1) || !bidiagonal()) return 1;
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
    if (!drivers() || !step_limits()) {
        std::fprintf(stderr, "Bisection driver regression\n");
        return 1;
    }
    for (INTEGER bits : {512, 4096}) {
        if (!budgets(bits) || !intervals()) {
            std::fprintf(stderr, "Rlaebz failed at %ld bits\n", long(bits));
            return 1;
        }
    }
#else
    if (!intervals()) {
        std::fprintf(stderr, "Rlaebz interval refinement failed\n");
        return 1;
    }
#endif
    return 0;
}
