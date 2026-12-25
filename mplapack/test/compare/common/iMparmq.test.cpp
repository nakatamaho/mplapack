// Mixed-case tuning and numerical regression for multishift QR and GGHD3.
#include <cstdio>
#include <cstdlib>
#include <type_traits>
#include <vector>
#include <mpblas.h>
#include <mplapack.h>

template <class T> using Matrix = std::vector<T>;
template <class T> constexpr bool real_case = std::is_same<T, REAL>::value;

struct Samples {
    unsigned seed = 17;
    double next() { return ((seed = seed * 1664525u + 1013904223u) >> 16) / 65536.0 - 0.5; }
    template <class T> T value() {
        double x = next();
        if constexpr (real_case<T>) return T(x);
        else return T(x, next());
    }
};

template <class T> struct Check {
    const char *name;
    INTEGER n, lw;
    REAL unit = castREAL(n) * Rlamch("P");
    Matrix<T> r = Matrix<T>(n * n);

    bool fail(const char *what, INTEGER index, REAL value) {
        fprintf(stderr, "%s n=%ld lwork=%ld: %s (index=%ld, value=%.8g)\n", name, long(n), long(lw), what, long(index), cast2double(value));
        return false;
    }
    bool residual(const char *what, REAL ratio, INTEGER col = 0) {
        return (ratio >= 0 && ratio <= 100) || fail(what, col, ratio);
    }
    REAL norm(Matrix<T> &a, INTEGER j = 0, INTEGER cols = 0) {
        REAL tmp;
        if constexpr (real_case<T>) return Rlange("F", n, cols ? cols : n, a.data() + n * j, n, &tmp);
        else return Clange("F", n, cols ? cols : n, a.data() + n * j, n, &tmp);
    }
    void multiply(Matrix<T> &a, Matrix<T> &b, bool adjoint = false, bool subtract = false) {
        const T alpha(subtract ? -1.0 : 1.0), beta(subtract ? 1.0 : 0.0);
        if constexpr (real_case<T>)
            Rgemm(adjoint ? "T" : "N", "N", n, n, n, alpha, a.data(), n, b.data(), n, beta, r.data(), n);
        else
            Cgemm(adjoint ? "C" : "N", "N", n, n, n, alpha, a.data(), n, b.data(), n, beta, r.data(), n);
    }
    bool orthogonal(const char *what, Matrix<T> &q) {
        multiply(q, q, true);
        for (INTEGER i = 0; i < n; ++i) r[i * (n + 1)] -= T(1.0);
        return residual(what, norm(r) / unit);
    }
    bool transform(const char *what, Matrix<T> &a, Matrix<T> &z, Matrix<T> &q, Matrix<T> &h) {
        multiply(a, z);
        multiply(q, h, false, true);
        return residual(what, norm(r) / (unit * norm(a)));
    }
};

template <class T> bool check_qr(INTEGER n, bool schur, bool full) {
    Check<T> c{schur ? (real_case<T> ? "Rhseqr" : "Chseqr") : (real_case<T> ? "Rgeev" : "Cgeev"), n, 64 * n};
    Matrix<T> a(n * n, T(0.0)), z(n * n), w(n), work(c.lw);
    Matrix<REAL> wi(n), rw(2 * n);
    Samples s;
    for (INTEGER j = 0; j < n; ++j)
        for (INTEGER i = 0; i < n && i <= j + 1; ++i) a[i + j * n] = s.value<T>();
    // Keep NH=150 for the accumulation query, but split off a triangular
    // leading block in the short run. The trailing 90 still need QR sweeps.
    if (schur && !full) {
        for (INTEGER j = 0; j < n - 90; ++j) a[j + 1 + j * n] = T(0.0);
    }
    auto h = a;
    INTEGER info = 0;
    if constexpr (real_case<T>) {
        if (schur)
            Rhseqr("S", "I", n, 1, n, h.data(), n, w.data(), wi.data(), z.data(), n, work.data(), c.lw, info);
        else
            Rgeev("N", "V", n, h.data(), n, w.data(), wi.data(), c.r.data(), 1, z.data(), n, work.data(), c.lw, info);
    } else {
        if (schur)
            Chseqr("S", "I", n, 1, n, h.data(), n, w.data(), z.data(), n, work.data(), c.lw, info);
        else
            Cgeev("N", "V", n, h.data(), n, w.data(), c.r.data(), 1, z.data(), n, work.data(), c.lw, rw.data(), info);
    }
    if (info) return c.fail("INFO", 0, castREAL(info));
    if (schur) return c.orthogonal("Z orthogonality", z) && c.transform("AZ-ZH", a, z, z, h);

    // Check components before passing them to the norm or BLAS kernels.
    for (INTEGER k = 0; k < n * n; ++k) {
        REAL magnitude = abs(z[k]);
        if (!(magnitude >= 0 && magnitude <= 2)) return c.fail("invalid eigenvector entry", k, magnitude);
    }
    c.multiply(a, z);
    REAL scale = c.unit * c.norm(a);
    for (INTEGER j = 0; j < n;) {
        INTEGER cols = 1;
        if constexpr (real_case<T>) {
            if (wi[j] != 0) {
                if (!(wi[j] > 0 && j + 1 < n && wi[j + 1] == -wi[j] && w[j + 1] == w[j]))
                    return c.fail("invalid conjugate pair", j + 1, wi[j]);
                cols = 2;
            }
        }
        // GEEV returns unit vectors; two real columns encode one complex vector.
        REAL zn = c.norm(z, j, cols);
        if (!(zn > 0 && abs(zn - REAL(1.0)) <= 100 * c.unit)) return c.fail("eigenvector norm", j + 1, zn);
        for (INTEGER k = n * j; k < n * (j + cols); ++k) {
            c.r[k] -= w[j] * z[k];
            if constexpr (real_case<T>) {
                if (cols == 2) {
                    if (k < n * (j + 1)) c.r[k] += wi[j] * z[k + n];
                    else c.r[k] -= wi[j] * z[k - n];
                }
            }
        }
        if (!c.residual("Av-lambda*v", c.norm(c.r, j, cols) / (scale * zn), j + 1)) return false;
        j += cols;
    }
    return true;
}

template <class T> bool check_gg(INTEGER n, INTEGER margin, bool accumulate = false) {
    INTEGER lo = 1 + margin, hi = n - margin, info = 0;
    Check<T> c{real_case<T> ? "Rgghd3" : "Cgghd3", n, -1};
    Matrix<T> a(n * n, T(0.0)), b = a, q = a, z = a;
    Samples s;
    for (INTEGER j = 0; j < n; ++j) {
        for (INTEGER i = 0; i < n; ++i) {
            if (i <= j || (j >= margin && i < hi)) a[i + j * n] = s.value<T>();
            if (i <= j) b[i + j * n] = s.value<T>();
        }
        b[j * (n + 1)] += T(2.0);
    }
    auto h = a, t = b;
    auto call = [&](T *work, const char *cq = "I", const char *cz = "I") {
        if constexpr (real_case<T>)
            Rgghd3(cq, cz, n, lo, hi, h.data(), n, t.data(), n, q.data(), n, z.data(), n, work, c.lw, info);
        else
            Cgghd3(cq, cz, n, lo, hi, h.data(), n, t.data(), n, q.data(), n, z.data(), n, work, c.lw, info);
    };
    T query;
    call(&query);
    if (info) return c.fail("query INFO", 0, castREAL(info));
    INTEGER opt;
    if constexpr (real_case<T>) opt = castINTEGER(query);
    else opt = castINTEGER(query.real());
    if (opt < 1) return c.fail("query", 0, castREAL(opt));
    for (INTEGER lw : {INTEGER(1), opt / 2, opt}) {
        if ((margin && lw != opt) || (accumulate && lw == 1)) continue;
        c.lw = lw;
        Matrix<T> work(lw);
        h = a;
        t = b;
        call(work.data());
        if (info) return c.fail("INFO", 0, castREAL(info));
        if (accumulate) {
            // Left multiplication by the reversal permutation moves trailing
            // rows into the leading rows skipped for identity initialization.
            const auto qi = q, zi = z;
            Matrix<T> p(n * n, T(0.0));
            for (INTEGER j = 0; j < n; ++j) p[n - 1 - j + j * n] = T(1.0);
            for (const char *mode : {"IV", "VI", "VV"}) {
                h = a;
                t = b;
                q = z = p;
                call(work.data(), mode, mode + 1);
                if (info) return c.fail(mode, 0, castREAL(info));
                auto product = [&](const Matrix<T> &out, const Matrix<T> &ref, char comp) {
                    for (INTEGER j = 0; j < n; ++j)
                        for (INTEGER i = 0; i < n; ++i)
                            c.r[i + j * n] = out[i + j * n] - ref[(comp == 'V' ? n - 1 - i : i) + j * n];
                    return c.residual(mode, c.norm(c.r) / c.unit);
                };
                if (!product(q, qi, mode[0]) || !product(z, zi, mode[1])) return false;
            }
            continue;
        }
        for (INTEGER j = 0; j < n; ++j) {
            for (INTEGER i = j + 1; i < n; ++i) {
                INTEGER k = i + j * n;
                if (i > j + 1 && h[k] != T(0.0)) return c.fail("H below subdiagonal", k, abs(h[k]));
                if (t[k] != T(0.0)) return c.fail("T below diagonal", k, abs(t[k]));
            }
        }
        if (!c.transform("AZ-QH", a, z, q, h) || !c.transform("BZ-QT", b, z, q, t) ||
            !c.orthogonal("Q orthogonality", q) || !c.orthogonal("Z orthogonality", z)) return false;
    }
    return true;
}

template <class T> bool numerical(bool full) {
    if (full) {
        for (INTEGER n : {64, 96, 128}) if (!check_gg<T>(n, 0)) return false;
    }
    // N=2*NB+2 reaches a second factor even at the default optimal NB=32.
    if (!check_gg<T>(66, 0, true)) return false;
    return check_gg<T>(96, 4) && check_qr<T>(150, true, full) && check_qr<T>(full ? 150 : 40, false, full);
}

int main() {
    auto acc = [](const char *name, INTEGER nh) { return iMparmq(16, name, " ", 256, 3, nh + 2, -1); };
    auto failure = [](const char *name) {
        fprintf(stderr, "ISPEC=16 selection failed for %s\n", name);
        return 1;
    };
    for (auto name : {"Rlaqr0", "Claqr4", "Rhseqr", "ChSeQr", "rlaqr0", "CLAQR4", "Rlaqr0_suffix"}) {
        if (acc(name, 149) != 0 || acc(name, 150) != 2 || iMlaenv(16, name, " ", 160, 1, 160, -1) != 2) return failure(name);
    }
    for (auto name : {"Rgghd3", "Cgghd3", "Rgghrd", "Cgghrd"}) {
        if (acc(name, 13) != 1 || acc(name, 14) != 2) return failure(name);
    }
    for (auto name : {"", "Rlaq", "Rlaqz0"}) if (acc(name, 160)) return failure(name);
    if (acc("Ctrexc", 160) != 2) return failure("Ctrexc");
    // Run the workspace sweep and large GEEV on double or by explicit request.
    bool full = std::is_same<REAL, double>::value || std::getenv("MPLAPACK_IPARMQ_FULL");
    if (!numerical<REAL>(full) || !numerical<COMPLEX>(full)) return 1;
    printf("*** Testing iMparmq successful ***\n");
    return 0;
}
