#pragma once
#include "mpfr_cuda_stack.h"
#include "mpfr_pack_cuda.h"
#include "sytrd_launch.h"
#include <stdexcept>

namespace mpfr_trd {
using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }
static void check(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
}
using Range = mplapack_mpfr_cuda::eigen_range;
static bool in_range(const REAL &v, Range r) {
    return mplapack_mpfr_cuda_host::eigen_operand(v.get_mpfr_t(), r);
}
static bool in_range(const COMPLEX &v, Range r) {
    return mplapack_mpfr_cuda_host::eigen_operand(mpc_realref(v.mpc_data()), r) &&
           mplapack_mpfr_cuda_host::eigen_operand(mpc_imagref(v.mpc_data()), r);
}
static void encode(F &r, mpfr_srcptr x) {
    if (mpfr_get_prec(x) != 512 || !mplapack_mpfr_cuda_host::pack<512>(x, r, 1073741823L))
        throw std::range_error("SYTRD operand");
    r.sign = mpfr_signbit(x) ? -1 : 1;
}
static void encode(F &r, const REAL &v) { encode(r, v.get_mpfr_t()); }
static void encode(Z &r, const COMPLEX &v) {
    encode(r.re, mpc_realref(v.mpc_data()));
    encode(r.im, mpc_imagref(v.mpc_data()));
}
static void decode(mpfr_ptr x, const F &r) {
    if (r.is_zero())
        mpfr_set_zero(x, r.sign);
    else
        mplapack_mpfr_cuda_host::unpack<512>(r, x);
}
static void decode(REAL &v, const F &r) { decode(v.get_mpfr_t(), r); }
static void decode(COMPLEX &v, const Z &r) {
    decode(mpc_realref(v.mpc_data()), r.re);
    decode(mpc_imagref(v.mpc_data()), r.im);
}

constexpr size_t stack_bytes = 8192;
// Matrix, products, two panels and three vectors in one allocation.
static size_t elements(size_t n) { return n * (2 * n + 67); }
template <bool C> using Packed = std::conditional_t<C, Z, F>;
template <bool C> bool fits(int n) {
    size_t free, total;
    int id;
    cudaDeviceProp prop;
    if (cudaGetDevice(&id) != cudaSuccess || cudaGetDeviceProperties(&prop, id) != cudaSuccess ||
        cudaMemGetInfo(&free, &total) != cudaSuccess)
        return false;
    return mplapack_mpfr_cuda::deduct_stack_growth(free, stack_bytes, prop.multiProcessorCount,
                                                   prop.maxThreadsPerMultiProcessor) &&
           elements(n) * sizeof(Packed<C>) + sizeof(int) <= free - free / 8;
}
template <bool C> struct __attribute__((visibility("hidden"))) device {
    using T = Packed<C>;
    using V = std::conditional_t<C, COMPLEX, REAL>;
    int ld;
    bool upper;
    times &time;
    mplapack_mpfr_cuda::mpfr_stack_guard stack{stack_bytes};
    std::vector<T> host;
    T *matrix = nullptr, *products, *panel, *work, *x, *scaled, *y, one, minus;
    int *bad;
    Range range;
    device(int n, bool u, times &t) : ld(n), upper(u), time(t), host(n * 32) {
        if (!mplapack_mpfr_cuda_host::eigen_limits(range))
            throw std::range_error("SYTRD range");
        if (stack.error)
            throw std::runtime_error("SYTRD stack");
        encode(one, V(1.));
        encode(minus, -V(1.));
        check(cudaMalloc(&matrix, elements(n) * sizeof(T) + sizeof(int)));
        products = matrix + n * n;
        panel = products + n * n;
        work = panel + n * 32;
        x = work + n * 32;
        scaled = x + n;
        y = scaled + n;
        bad = reinterpret_cast<int *>(y + n);
    }
    ~device() { if (matrix) cleanup(); }
    cudaError_t cleanup() noexcept {
        auto sync = cudaStreamSynchronize(nullptr);
        auto status = cudaFree(matrix);
        matrix = nullptr;
        return sync != cudaSuccess ? sync : status;
    }
    T *active(int n) { return matrix + (upper ? 0 : (ld - n) * (ld + 1)); }
    void send(T *dst, const void *src, int n) {
        auto a = static_cast<const V *>(src);
        for (int i = 0; i < n; i++) {
            if (!in_range(a[i], range)) throw std::range_error("SYTRD input");
            encode(host[i], a[i]);
        }
        check(cudaMemcpy(dst, host.data(), n * sizeof(T), cudaMemcpyHostToDevice));
    }
    void receive(void *dst, T *src, int n) {
        check(cudaMemcpy(host.data(), src, n * sizeof(T), cudaMemcpyDeviceToHost));
        auto a = static_cast<V *>(dst);
        for (int i = 0; i < n; i++)
            decode(a[i], host[i]);
    }
    void verify() {
        check(cudaGetLastError());
        int failed;
        check(cudaMemcpy(&failed, bad, sizeof(int), cudaMemcpyDeviceToHost));
        if (failed)
            throw std::range_error("SYTRD exponent");
    }
};
template <bool C> device<C> *create(int n, bool upper, bool, times &t) { return new device<C>(n, upper, t); }
template <bool C> void destroy(device<C> *p) { delete p; }
template <bool C> void upload(device<C> *p, const void *matrix) {
    auto start = Clock::now();
    check(cudaMemset(p->bad, 0, sizeof(int)));
    int n = p->ld;
    for (int j = 0; j < n; j += 32)
        p->send(p->matrix + j * n, static_cast<const typename device<C>::V *>(matrix) + j * n, n * std::min(32, n - j));
    p->time.upload += since(start);
}
template <bool C> void download(device<C> *p, int col, int count, void *out) {
    auto start = Clock::now();
    p->receive(out, p->matrix + col * p->ld, count * p->ld);
    p->time.download += since(start);
}
template <bool C> void submit(device<C> *p, int n, const void *v) {
    auto start = Clock::now();
    p->send(p->x, v, n);
    p->time.exchange += since(start);
    start = Clock::now();
    mv(p->upper, n, p->ld, p->active(n), p->x, p->scaled, p->products, p->y, p->one, {p->bad, p->range});
    p->time.symv += since(start);
}
template <bool C> void finish(device<C> *p, int n, void *w) {
    auto start = Clock::now();
    p->verify();
    p->time.symv += since(start);
    start = Clock::now();
    p->receive(w, p->y, n);
    p->time.exchange += since(start);
}
template <bool C> void update(device<C> *p, int n, const void *a, const void *w) {
    auto start = Clock::now();
    int ld = p->ld;
    p->send(p->panel, a, 32 * ld);
    p->send(p->work, w, 32 * ld);
    p->time.exchange += since(start);
    start = Clock::now();
    rank2k(p->upper, n, 32, ld, p->panel + (p->upper ? 0 : ld - n), p->work + (p->upper ? 0 : 32), p->active(n),
           p->minus, {p->bad, p->range});
    p->verify();
    p->time.syr2k += since(start);
}
} // namespace mpfr_trd
