#include "blas3_kernel_cuda.h"
#include "sytrd_launch.h"
namespace mpfr_trd {
using E = mplapack_mpfr_cuda::l3_fixed_engine<512, true, mplapack_mpfr_cuda::eigen_range>;

#define DEV __device__ __forceinline__
DEV void zero(F &a) {
    a.set_zero();
    a.sign = 1;
}
DEV void zero(Z &a) {
    zero(a.re);
    zero(a.im);
}
DEV bool empty1(const F &a) { return a.is_zero(); }
DEV bool empty1(const Z &a) { return empty1(a.re) && empty1(a.im); }
DEV void realonly(F &) {}
DEV void realonly(Z &a) { zero(a.im); }
DEV void adj(F &) {}
DEV void adj(Z &a) { a.im.sign *= -1; }
DEV void add(E &e, F &a, const F &b) { e.add(a, a, b); }
DEV void add(E &e, Z &a, const Z &b) {
    add(e, a.re, b.re);
    add(e, a.im, b.im);
}
__device__ __noinline__ void mul(E &e, F &o, const F &a, const F &b) { e.mul(o, a, b); }
// Exact two-product sums, one rounding per component. Both zero terms
// must be negative to yield -0; nonzero exact cancellation gives +0.
DEV void repair(F &r, const F &a, const F &b, const F &c, const F &d, int s) {
    if (r.is_zero())
        r.sign = (a.is_zero() || b.is_zero()) && a.sign * b.sign < 0 && s * c.sign * d.sign < 0 ? -1 : 1;
}
__device__ __noinline__ void mul(E &e, Z &o, const Z &a, const Z &b) {
    o = cu_fp::cu_cmul<512>(a, b);
    repair(o.re, a.re, b.re, a.im, b.im, -1);
    repair(o.im, a.re, b.im, a.im, b.re, 1);
    e.checked(o.re);
    e.checked(o.im);
}
DEV void diag(E &e, F &o, const F &a, const F &b) { mul(e, o, a, b); }
DEV void diag(E &e, Z &o, const Z &a, const Z &b) {
    mul(e, o.re, a.re, b.re);
    mul(e, o.im, a.im, b.re);
}
DEV void check(E &e, Status status) {
    if (!e.ok)
        atomicExch(status.bad, 1);
}
template <class T> __global__ void scale(int n, T *x, T *y, T alpha, Status bad) {
    int i = blockIdx.x * 32 + threadIdx.x;
    if (i < n) {
        E e{bad.range};
        mul(e, y[i], alpha, x[i]);
        check(e, bad);
    }
}
// One thread per product; never reassociate the row reduction. Keep
// rectangular dimensions and independent pitches for general panel BLAS.
enum class Shape { symmetric, normal, adjoint };
template <Shape op, class T>
__global__ void products(bool upper, int m, int n, int ld, T *A, T *x, T *s, T *P, Status bad) {
    int h = blockIdx.x * 64 + threadIdx.x;
    if (h >= m * n)
        return;
    int i = h % m, j = h / m;
    E e{bad.range};
    if (op == Shape::symmetric && i == j)
        diag(e, P[h], s[j], A[i + j * ld]);
    else if (op == Shape::adjoint || (op == Shape::symmetric && (upper ? i > j : i < j))) {
        T a = A[j + i * ld];
        adj(a);
        mul(e, P[h], a, x[j]);
    } else
        mul(e, P[h], s[j], A[i + j * ld]);
    check(e, bad);
}
// Upper accumulates the reflected dot before the diagonal; lower
// finishes the direct sum first and adds the reflected dot last.
template <Shape op, class T> __global__ void fold(bool upper, int m, int n, T *P, T *y, T alpha, Status bad) {
    int i = blockIdx.x * 32 + threadIdx.x;
    if (i >= m)
        return;
    E e{bad.range};
    T acc, save;
    zero(acc);
    zero(save);
    for (int j = 0; j < n; j++) {
        T v = P[i + j * m];
        if (op == Shape::symmetric && upper && i == j) {
            T t;
            mul(e, t, alpha, acc);
            add(e, v, t);
            zero(acc);
        }
        add(e, acc, v);
        if (op == Shape::symmetric && !upper && i == j) {
            save = acc;
            zero(acc);
        }
    }
    if (op == Shape::adjoint || (op == Shape::symmetric && !upper)) {
        T t;
        mul(e, t, alpha, acc);
        add(e, save, t);
        acc = save;
    }
    y[i] = acc;
    check(e, bad);
}
// With paired=false each element follows a single GEMM update, without
// triangle masking or zero skipping. Paired terms round before adding C.
template <bool paired, bool transB, class T>
__global__ void update(bool upper, int m, int n, int k, T *A, int lda, T *B, int ldb, T *C, int ld, T alpha, Status bad) {
    int h = blockIdx.x * 64 + threadIdx.x, i = h % m, j = h / m;
    if (j >= n || (paired && (upper ? i > j : i < j)))
        return;
    E e{bad.range};
    T c = C[i + j * ld];
    if (paired && i == j)
        realonly(c);
    for (int l = 0; l < k; l++) {
        T b = transB ? B[j + l * ldb] : B[l + j * ldb], t, p;
        if (paired && empty1(A[j + l * lda]) && empty1(b))
            continue;
        if (transB)
            adj(b);
        mul(e, t, alpha, b);
        mul(e, p, A[i + l * lda], t);
        if constexpr (paired) {
            T q;
            mul(e, t, alpha, A[j + l * lda]);
            adj(t);
            mul(e, q, B[i + l * ldb], t);
            add(e, p, q);
            if (i == j)
                realonly(p);
        }
        add(e, c, p);
    }
    C[i + j * ld] = c;
    check(e, bad);
}
template <class T> void mv(bool upper, int n, int ld, T *a, T *x, T *s, T *p, T *y, T one, Status bad) {
    scale<<<(n + 31) / 32, 32>>>(n, x, s, one, bad);
    if (cudaPeekAtLastError() != cudaSuccess)
        return;
    products<Shape::symmetric><<<(n * n + 63) / 64, 64>>>(upper, n, n, ld, a, x, s, p, bad);
    if (cudaPeekAtLastError() != cudaSuccess)
        return;
    fold<Shape::symmetric><<<(n + 31) / 32, 32>>>(upper, n, n, p, y, one, bad);
}
template <class T> void rank2k(bool upper, int n, int k, int ld, T *a, T *b, T *c, T alpha, Status bad) {
    update<true, true><<<(n * n + 63) / 64, 64>>>(upper, n, n, k, a, ld, b, ld, c, ld, alpha, bad);
}
template void mv<F>(bool, int, int, F *, F *, F *, F *, F *, F, Status);
template void rank2k<F>(bool, int, int, int, F *, F *, F *, F, Status);
template void mv<Z>(bool, int, int, Z *, Z *, Z *, Z *, Z *, Z, Status);
template void rank2k<Z>(bool, int, int, int, Z *, Z *, Z *, Z, Status);
template <class T> void general_mv(bool trans, int m, int n, int ld, T *a, T *x, T *s, T *p, T *y, T one, Status bad) {
    if (trans) {
        products<Shape::adjoint><<<(n * m + 63) / 64, 64>>>(false, n, m, ld, a, x, s, p, bad);
        if (cudaPeekAtLastError() == cudaSuccess)
            fold<Shape::adjoint><<<(n + 31) / 32, 32>>>(false, n, m, p, y, one, bad);
    } else {
        scale<<<(n + 31) / 32, 32>>>(n, x, s, one, bad);
        if (cudaPeekAtLastError() != cudaSuccess)
            return;
        products<Shape::normal><<<(n * m + 63) / 64, 64>>>(false, m, n, ld, a, x, s, p, bad);
        if (cudaPeekAtLastError() == cudaSuccess)
            fold<Shape::normal><<<(m + 31) / 32, 32>>>(false, m, n, p, y, one, bad);
    }
}
// Packed panels have no padding. Never combine the two trailing updates.
template <class T> void general_update(bool trans, int m, int n, int k, T *a, T *b, T *c, int ld, T alpha, Status bad) {
    if (trans)
        update<false, true><<<(m * n + 63) / 64, 64>>>(false, m, n, k, a, m, b, n, c, ld, alpha, bad);
    else
        update<false, false><<<(m * n + 63) / 64, 64>>>(false, m, n, k, a, m, b, k, c, ld, alpha, bad);
}
template void general_mv(bool, int, int, int, F *, F *, F *, F *, F *, F, Status);
template void general_update(bool, int, int, int, F *, F *, F *, int, F, Status);
template void general_mv(bool, int, int, int, Z *, Z *, Z *, Z *, Z *, Z, Status);
template void general_update(bool, int, int, int, Z *, Z *, Z *, int, Z, Status);
#include "org_device.cuh"
} // namespace mpfr_trd
