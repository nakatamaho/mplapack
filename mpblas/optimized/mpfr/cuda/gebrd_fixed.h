// Included inside frb512::gebrd_ns. The generated drivers retain their
// fcall, norm setup and commit. Only redirect the staged reduction.
extern "C" void mplapack_mpfr_gebrd_pending() __attribute__((weak));
static thread_local bool resident_requested = false;
namespace {
using mpfr_trd::F;
using mpfr_trd::Z;
void check(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
}
void encode(F &v, const REAL &x) {
    static_assert(sizeof(v.m) == sizeof(x.v.m));
    if (x.is_zero())
        v.set_zero();
    else {
        v.exp = x.v.exp;
        std::memcpy(v.m, x.v.m, sizeof(v.m));
    }
    v.sign = x.v.sign;
}
void decode(REAL &x, const F &v) {
    if (v.is_zero())
        x.v.set_zero();
    else {
        x.v.exp = v.exp;
        std::memcpy(x.v.m, v.m, sizeof(v.m));
    }
    x.v.sign = v.sign;
    fr_check(x);
}
void encode(Z &v, const COMPLEX &x) {
    encode(v.re, x.re);
    encode(v.im, x.im);
}
void decode(COMPLEX &x, const Z &v) {
    decode(x.re, v.re);
    decode(x.im, v.im);
}

#include "panel_overlap.h"
template <class V> struct Reduction {
    PanelOverlap<V> overlap;
    static constexpr bool complex_case = std::is_same_v<V, COMPLEX>;
    using T = std::conditional_t<complex_case, Z, F>;
    int rows, cols;
    V *base;
    mplapack_mpfr_cuda::mpfr_stack_guard stack{8192};
    std::vector<T> buf;
    T *matrix = nullptr, *products, *left, *right, *scaled;
    int *bad;
    mplapack_mpfr_cuda::eigen_range range;
    int calls = 0, updates = 0, panels = 0;
    Reduction(int m, int n, V *a) : rows(m), cols(n), base(a), buf(32 * std::max(m, n)) {
        // fcall has already applied the CPU driver's range guards.
        const auto &limits = mplapack_freal_tls;
        if (limits.emin < -1073741823L || limits.emax > 1073741823L)
            throw "GEBRD range";
        range = {int(limits.emin), int(limits.emax)};
        if (stack.error)
            throw "stack";
        check(cudaMalloc(&matrix, sizeof(T) * (2UL * m * n + 33UL * (m + n)) + sizeof(int)));
        products = matrix + m * n;
        left = products + m * n;
        right = left + 32 * m;
        scaled = right + 32 * n;
        bad = reinterpret_cast<int *>(scaled + m + n);
    }
    Reduction(const Reduction &) = delete;
    Reduction &operator=(const Reduction &) = delete;
    ~Reduction() { if (matrix) cleanup(); }
    cudaError_t cleanup() noexcept {
        auto sync = cudaStreamSynchronize(nullptr);
        auto status = cudaFree(matrix);
        matrix = nullptr;
        return sync != cudaSuccess ? sync : status;
    }
    void release() { check(cleanup()); }
    void verify() {
        check(cudaGetLastError());
        int failed;
        check(cudaMemcpy(&failed, bad, sizeof(int), cudaMemcpyDeviceToHost));
        if (failed)
            throw "exponent";
    }
    void send(T *dst, V *a, int m, int n, int ld) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < m; i++)
                encode(buf[i + j * m], a[i + j * ld]);
        check(cudaMemcpy(dst, buf.data(), sizeof(T) * m * n, cudaMemcpyHostToDevice));
    }
    // Fetch the next L-shaped panel, not the trailing rectangle. At
    // crossover fetch the entire remainder for the original GEBD2.
    void fetch(V *a, int m, int n) {
        for (int j = 0; j < n; j += 32) {
            int width = std::min(32, n - j);
            V *p = a + j * rows;
            check(cudaMemcpy2D(buf.data(), m * sizeof(T), matrix + (p - base), rows * sizeof(T), m * sizeof(T), width,
                               cudaMemcpyDeviceToHost));
            for (int l = 0; l < width; l++)
                for (int i = 0; i < m; i++)
                    decode(p[i + l * rows], buf[i + l * m]);
        }
    }
    void start() {
        check(cudaMemset(bad, 0, sizeof(int)));
        for (int j = 0; j < cols; j += 32)
            send(matrix + j * rows, base + j * rows, rows, std::min(32, cols - j), rows);
    }
    void exchange(const char *op, INTEGER m, INTEGER n, V alpha, V *a, INTEGER ld, V *x, INTEGER ix, V beta, V *y,
                  INTEGER iy) {
        if (m <= 32 || n <= 32) {
            return overlap.short_mv({op,m,n,alpha,a,ld,x,ix,beta,y,iy}, [this](V *dst) { finish(dst); });
        }
        // The long GEMVs read a still pristine suffix. For an upper
        // reduction the first product excludes the current column;
        // for a lower reduction it excludes the current row instead.
        bool trans = *op != 'N';
        if (ld != rows || a != base + (rows - m) + (cols - n) * rows || iy != 1 || alpha != V(1.) || beta != V(0.) ||
            trans != ((rows >= cols) ^ (calls % 2)))
            throw "LABRD schedule";
        T one;
        encode(one, alpha);
        T *in = trans ? left : right, *out = trans ? right : left;
        send(in, x, 1, trans ? m : n, ix);
        mpfr_trd::general_mv(trans, m, n, ld, matrix + (a - base), in, scaled, products, out, one, {bad, range});
        pending = out;
        length = trans ? n : m;
        if (overlap.enabled) {
            if (mplapack_mpfr_gebrd_pending) mplapack_mpfr_gebrd_pending();
            return overlap.begin(x,y);
        }
        finish(y);
    }
    T *pending;
    int length;
    void finish(V *y) {
        verify();
        int len = length;
        T *out = pending;
        check(cudaMemcpy(buf.data(), out, len * sizeof(T), cudaMemcpyDeviceToHost));
        for (int i = 0; i < len; i++)
            decode(y[i], buf[i]);
        ++calls;
    }
    void trailing(const char *, const char *op, INTEGER m, INTEGER n, INTEGER k, V alpha, V *a, INTEGER lda, V *b,
                  INTEGER ldb, V, V *c, INTEGER ld) {
        bool trans = *op != 'N';
        if (trans != (updates % 2 == 0) || k > 32 || ld != rows || calls != 2 * k)
            throw "GEBRD schedule";
        T factor;
        encode(factor, alpha);
        send(left, a, m, k, lda);
        send(right, b, trans ? n : k, trans ? k : n, ldb);
        mpfr_trd::general_update(trans, m, n, k, left, right, matrix + (c - base), ld, factor, {bad, range});
        verify();
        ++updates;
        if (!trans) {
            if (std::min(m, n) <= 128)
                fetch(c, m, n);
            else {
                fetch(c, m, k);
                fetch(c + k * ld, k, n - k);
            }
            calls = 0;
            ++panels;
        }
    }
#define Rgemv exchange
#define Cgemv exchange
#include "../../../../mplapack/reference/Rlabrd.cpp"
#include "../../../../mplapack/reference/Clabrd.cpp"
#undef Rgemv
#undef Cgemv
#define Rgemm trailing
#define Cgemm trailing
#include "../../../../mplapack/reference/Rgebrd.cpp"
#include "../../../../mplapack/reference/Cgebrd.cpp"
#undef Rgemm
#undef Cgemm
};
} // namespace
#define BRD_FIXED(NAME, V)                                                                                             \
    void NAME(INTEGER m, INTEGER n, V *a, INTEGER ld, REAL *d, REAL *e, V *q, V *p, V *w, INTEGER lw, INTEGER &info) { \
        if (!resident_requested)                                                                                       \
            return cpu_##NAME(m, n, a, ld, d, e, q, p, w, lw, info);                                                   \
        Reduction<V> gpu(m, n, a);                                                                                     \
        gpu.start();                                                                                                   \
        gpu.NAME(m, n, a, ld, d, e, q, p, w, lw, info);                                                                \
        if (!gpu.panels || info)                                                                                       \
            throw "no panels";                                                                                         \
        gpu.release();                                                                                                 \
    }
BRD_FIXED(Rgebrd, REAL)
BRD_FIXED(Cgebrd, COMPLEX)
#undef BRD_FIXED
