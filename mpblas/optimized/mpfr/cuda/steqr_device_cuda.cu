#include "steqr_transport.h"
#include <chrono>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include "blas3_kernel_cuda.h"
#include "mpfr_cuda_stack.h"
#include "../../../../mplapack/optimized/common/rotation_ring.cuh"

namespace mplapack_mpfr_cuda {
namespace {
using mplapack_rotations::check;
using F = Limb512;
using Engine = l3_fixed_engine<512, true, eigen_range>;

// Share the RN bodies across both directions, products and components.
__device__ __noinline__ void product(Engine &e, F &r, const F &c, const F &x, int cross) {
    e.mul(r, c, x);
    // frb512::fc_part for (c,+0)*Z: a zero product is added to
    // -0*Im(Z) or +0*Re(Z). Only two negative terms give -0.
    if (cross > 0 && r.is_zero()) r.sign = 1;
}
__device__ __noinline__ void combine(Engine &e, F &out, const F &c, const F &y, int cy,
                                   const F &s, const F &x, int cx, bool subtract) {
    F a, b;
    product(e, a, c, y, cy);
    product(e, b, s, x, cx);
    // Share one addition body. Flip even a zero (cu_neg drops its sign).
    if (subtract) b.sign = -b.sign;
    e.add(out, a, b);
}

// Save the companion signs before overwriting either plane.
__device__ __forceinline__ void rotate_pair(Engine &e, F *x, F *y, const Rotation512 &p, size_t plane) {
    const int xr = x->sign, yr = y->sign;
#pragma unroll 1
    for (int q = 0; q <= int(plane != 0); ++q) {
        const int cx = q ? xr : (plane ? -x[plane].sign : 0);
        const int cy = q ? yr : (plane ? -y[plane].sign : 0);
        F right, left;
        combine(e, right, p.c, y[q*plane], cy, p.s, x[q*plane], cx, true);
        combine(e, left, p.s, y[q*plane], cy, p.c, x[q*plane], cx, false);
        x[q*plane] = left;
        y[q*plane] = right;
    }
}

__device__ __forceinline__ void rotate_rows(F *z, size_t n, size_t count, bool forward, bool complex_z,
                                            const Rotation512 *pairs, int *bad, size_t plane, eigen_range range) {
    size_t i = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (i >= n) return;
    Engine e{range};
    for (size_t k = 0; k < count; ++k) {
        const size_t j = forward ? k : count-1-k;
        const auto &p = pairs[j];
        if (!p.active) continue;
        F *x = z + j*n + i, *y = x + n;
        rotate_pair(e, x, y, p, complex_z ? plane : 0);
    }
    if (!e.ok) atomicExch(bad, 1);
}

// Keep STEQR's square kernel and launch ABI separate from the rectangular
// specialization. Both inline exactly the same ordered pair arithmetic.
__global__ void rotate(F *z, size_t n, size_t count, bool forward, bool complex_z,
                       const Rotation512 *pairs, int *bad, eigen_range range) {
    rotate_rows(z, n, count, forward, complex_z, pairs, bad, n*n, range);
}
__global__ void rotate_rect(F *z, size_t n, size_t count, bool forward, bool complex_z,
                            const Rotation512 *pairs, int *bad, size_t plane, eigen_range range) {
    rotate_rows(z, n, count, forward, complex_z, pairs, bad, plane, range);
}

struct Span { size_t first, count, offset; };
struct Batch { Span spans[32]; };

// A CTA owns complete rows. Edges sharing a column differ by at most
// one in j, so increasing s adds at least one tick to every dependency.
// Mirror absolute j, not the local offset, for a backward batch.
template<unsigned K>
__global__ void wave(F *z, size_t n, const Rotation512 *pairs, int *bad, eigen_range range,
                     size_t plane, Batch batch, unsigned used, bool forward, long long begin, long long end) {
    const unsigned s = threadIdx.x % K;
    const size_t row = size_t(blockIdx.x)*(128/K) + threadIdx.x/K;
    const Span span = batch.spans[s];
    Engine e{range};
    for (long long t = begin; t < end; ++t) {
        const long long j = forward ? t-2*s : 2*s-t;
        const size_t index = size_t(j) - span.first;
        if (row < n && s < used && index < span.count) {
            const auto &p = pairs[span.offset + index];
            if (p.active) {
                F *x = z + size_t(j)*n + row, *y = x+n;
                rotate_pair(e, x, y, p, plane);
            }
        }
        __syncthreads(); // includes masked stages and the partial last CTA
    }
    if (!e.ok) atomicExch(bad, 1);
}

template<unsigned K, bool Complex>
constexpr size_t window_bytes = (2*K+2)*(128/K)*(1+Complex)*sizeof(F);

// Column coordinate increases in sweep order. Stage s rotates (t-2s,t-2s+1).
// Incident edges in a later stage run at least one tick later. The active
// slot interval [t-2(used-1)-1,t+2] includes retirement and prefetch and has
// fewer than 2*K+2 steps between endpoints, so they cannot alias a live pair.
template<unsigned K, bool Complex>
__global__ void window(F *z, size_t n, const Rotation512 *pairs, int *bad, eigen_range range,
                       size_t plane, Batch batch, unsigned used, bool forward, size_t lo, size_t hi) {
    static_assert(alignof(F) <= 16);
    extern __shared__ __align__(16) unsigned long long scratch[];
    F *buf = reinterpret_cast<F *>(scratch);
    constexpr unsigned R = 128/K, W = 2*K+2, P = R*W;
    const unsigned s = threadIdx.x % K, r = threadIdx.x / K;
    const size_t row = size_t(blockIdx.x)*R + r;
    const int len = int(hi-lo);
    auto column = [&](int a) { return forward ? lo+a : hi-a; };
    auto slot = [&](int a) { return buf + r*W + unsigned(a)%W; };
    auto load = [&](int a) {
        const F *src = z + column(a)*n + row;
        F *dst = slot(a);
        *dst = *src;
        if constexpr (Complex) dst[P] = src[plane];
    };
    if (row < n && s < 2) load(s);
    __syncthreads();
    const Span span = batch.spans[s];
    Engine e{range};
    for (int t = 0; t <= len + 2*int(used-1) + 1; ++t) {
        if (row < n) {
            if (s == 0 && t+2 <= len) load(t+2);
            if (s == 1) {
                const int a = t - 2*int(used-1) - 1;
                if (a >= 0) {
                    F *dst = z + column(a)*n + row;
                    const F *src = slot(a);
                    *dst = *src;
                    if constexpr (Complex) dst[plane] = src[P];
                }
            }
            const int a = t - 2*int(s);
            if (s < used && a >= 0 && a < len) {
                const size_t j = forward ? lo+a : hi-a-1;
                const size_t index = j - span.first;
                if (index < span.count) {
                    const auto &p = pairs[span.offset + index];
                    if (p.active) {
                        F *x = slot(a), *y = slot(a+1);
                        if (!forward) { F *v = x; x = y; y = v; }
                        rotate_pair(e, x, y, p, Complex ? P : 0);
                    }
                }
            }
        }
        __syncthreads(); // publishes pairs and prefetch; orders slot reuse
    }
    if (!e.ok) atomicExch(bad, 1);
}

// Leave unmeasured architectures on the original wave. Sample the override
// once per transport: 1 requests the window for eligible waves only.
bool select_window() {
    if (const char *v = std::getenv("MPLAPACK_MPFR_CUDA_ROTATION_WINDOW")) {
        if (!std::strcmp(v,"0")) return false;
        if (!std::strcmp(v,"1")) return true;
    }
    int device, major, minor;
    return cudaGetDevice(&device) == cudaSuccess &&
           cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, device) == cudaSuccess && major == 7 &&
           cudaDeviceGetAttribute(&minor, cudaDevAttrComputeCapabilityMinor, device) == cudaSuccess && minor == 0;
}

template<bool rectangular> struct Rows final : SteqrTransport {
    size_t n, cols, bytes;
    bool complex_z;
    mpfr_stack_guard stack{8192};
    mplapack_rotations::RotationRing<Rotation512> packets;
    cudaStream_t stream = nullptr;
    F *matrix = nullptr;
    int *bad = nullptr;
    eigen_range range;
    using Clock = std::chrono::steady_clock;
    using Seconds = std::chrono::duration<double>;
    Batch batch{};
    unsigned capacity, used = 0;
    size_t total = 0;
    bool direction = false, use_window = false;
    long long begin = 0, end = 0;
    Rotation512 *slot = nullptr;
    Rows(size_t m, size_t k, bool c, eigen_range r, unsigned cap = 1)
        : n(m), cols(k), bytes(n*cols*sizeof(F)*(1+c)), complex_z(c), range(r), capacity(cap) {
        if (cap != 1 && cap != 16 && cap != 32) throw std::invalid_argument("Invalid rotation capacity");
    }
    ~Rows() override {
        if (stream) cudaStreamSynchronize(stream);
        if (bad) cudaFree(bad);
        if (matrix) cudaFree(matrix);
        if (stream) cudaStreamDestroy(stream);
    }
    void upload(const F *a) override {
        if (stack.error) throw std::runtime_error("STEQR stack");
        use_window = capacity > 1 && select_window();
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaMalloc(&matrix, bytes));
        check(cudaMalloc(&bad, sizeof(int)));
        packets.init(cols*capacity, capacity == 1 ? 8 : 2);
        check(cudaMemsetAsync(bad, 0, sizeof(int), stream));
        check(cudaMemcpyAsync(matrix, a, bytes, cudaMemcpyHostToDevice, stream));
        check(cudaStreamSynchronize(stream));
    }
    Rotation512 *acquire(size_t first, size_t count, bool forward) override {
        if (used) {
            const auto &last = batch.spans[used-1];
            // Separate distant splits or abrupt changes in sweep length.
            if (forward != direction || first > last.first + last.count + 8 ||
                last.first > first + count + 8 || count > 2*last.count + 8 ||
                last.count > 2*count + 8) flush();
        }
        if (!used) {
            auto start = Clock::now();
            slot = packets.acquire();
            stats.wait += Seconds(Clock::now()-start).count();
            ++stats.waits;
        }
        return slot + total;
    }
    void single(size_t first, size_t count, bool forward, Rotation512 *p) {
        if constexpr (rectangular)
            rotate_rect<<<(n+31)/32, 32, 0, stream>>>(matrix+first*n, n, count, forward, complex_z, p, bad, n*cols, range);
        else
            rotate<<<(n+31)/32, 32, 0, stream>>>(matrix+first*n, n, count, forward, complex_z, p, bad, range);
        check(cudaGetLastError());
    }
    void apply(size_t first, size_t count, bool forward) override {
        direction = forward;
        batch.spans[used] = {first, count, total};
        const long long j = first, length = count;
        const long long lo = (forward ? j : 1-j-length) + 2*used;
        if (!used || lo < begin) begin = lo;
        if (!used || lo+length > end) end = lo+length;
        total += count;
        if (++used == capacity) flush();
    }
    template<unsigned K>
    void launch_wave(const Rotation512 *p) {
        constexpr unsigned R = 128/K;
        const size_t blocks = (n+R-1)/R;
        const size_t plane = complex_z ? n*cols : 0;
        if (use_window) {
            size_t lo = batch.spans[0].first, hi = lo + batch.spans[0].count;
            for (unsigned s = 1; s < used; ++s) {
                const Span &a = batch.spans[s];
                if (a.first < lo) lo = a.first;
                if (a.first+a.count > hi) hi = a.first+a.count;
            }
            // Keep the global wave if the span is too long for signed ticks.
            if (hi-lo <= INT_MAX - 2*K - 2) {
                if (complex_z)
                    window<K,true><<<blocks,128,window_bytes<K,true>,stream>>>(matrix,n,p,bad,range,plane,batch,used,direction,lo,hi);
                else
                    window<K,false><<<blocks,128,window_bytes<K,false>,stream>>>(matrix,n,p,bad,range,plane,batch,used,direction,lo,hi);
                ++stats.window_waves;
                return;
            }
        }
        wave<K><<<blocks,128,0,stream>>>(matrix,n,p,bad,range,plane,batch,used,direction,begin,end);
    }
    void flush() override {
        if (!used) return;
        auto *p = packets.submit(total, stream);
        ++stats.batches;
        if (used < 3 || total < 16) {
            for (unsigned i = 0; i < used; ++i) {
                const auto &a = batch.spans[i];
                single(a.first, a.count, direction, p+a.offset);
            }
        } else {
            ++stats.waves;
            if (capacity == 32) launch_wave<32>(p);
            else launch_wave<16>(p);
            check(cudaGetLastError());
        }
        used = 0;
        total = 0;
    }
    void drain() override {
        flush();
        auto start = Clock::now();
        check(cudaStreamSynchronize(stream));
        stats.drain += Seconds(Clock::now()-start).count();
    }
    void download(F *a) override {
        flush();
        int failed = 0;
        check(cudaMemcpyAsync(a, matrix, bytes, cudaMemcpyDeviceToHost, stream));
        check(cudaMemcpyAsync(&failed, bad, sizeof(int), cudaMemcpyDeviceToHost, stream));
        drain();
        if (failed) throw std::range_error("STEQR device exponent");
    }
};
}
std::unique_ptr<SteqrTransport> steqr_transport(size_t n, bool complex_z, eigen_range range, unsigned capacity) {
    return std::make_unique<Rows<false>>(n, n, complex_z, range, capacity);
}
std::unique_ptr<SteqrTransport> bdsqr_transport(size_t rows, size_t cols, bool complex_z, eigen_range range, unsigned capacity) {
    return std::make_unique<Rows<true>>(rows, cols, complex_z, range, capacity);
}
}
