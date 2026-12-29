#include "steqr_transport.h"
#include <chrono>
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

// Component planes, column-major. Save the companion signs before
// overwriting either plane; all adjacent pairs of a row stay in order.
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
        const int xr = x->sign, yr = y->sign;
#pragma unroll 1
        for (int q = 0; q <= int(complex_z); ++q) {
            const int cx = q ? xr : (complex_z ? -x[plane].sign : 0);
            const int cy = q ? yr : (complex_z ? -y[plane].sign : 0);
            F right, left;
            combine(e, right, p.c, y[q*plane], cy, p.s, x[q*plane], cx, true);
            combine(e, left, p.s, y[q*plane], cy, p.c, x[q*plane], cx, false);
            x[q*plane] = left;
            y[q*plane] = right;
        }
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
                     Batch batch, unsigned used, bool forward, long long begin, long long end) {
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
                F right, left;
                combine(e, right, p.c, *y, 0, p.s, *x, 0, true);
                combine(e, left, p.s, *y, 0, p.c, *x, 0, false);
                *x = left;
                *y = right;
            }
        }
        __syncthreads(); // includes masked stages and the partial last CTA
    }
    if (!e.ok) atomicExch(bad, 1);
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
    bool direction = false;
    long long begin = 0, end = 0;
    Rotation512 *slot = nullptr;
    Rows(size_t m, size_t k, bool c, eigen_range r, unsigned cap = 1)
        : n(m), cols(k), bytes(n*cols*sizeof(F)*(1+c)), complex_z(c), range(r), capacity(cap) {}
    ~Rows() override {
        if (stream) cudaStreamSynchronize(stream);
        if (bad) cudaFree(bad);
        if (matrix) cudaFree(matrix);
        if (stream) cudaStreamDestroy(stream);
    }
    void upload(const F *a) override {
        if (stack.error) throw std::runtime_error("STEQR stack");
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaMalloc(&matrix, bytes));
        check(cudaMalloc(&bad, sizeof(int)));
        packets.init(cols*capacity, capacity == 1 ? 8 : 2);
        check(cudaMemsetAsync(bad, 0, sizeof(int), stream));
        check(cudaMemcpyAsync(matrix, a, bytes, cudaMemcpyHostToDevice, stream));
        check(cudaStreamSynchronize(stream));
    }
    Rotation512 *acquire(size_t first, size_t count, bool forward) override {
        if constexpr (rectangular) return packets.acquire();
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
        if constexpr (rectangular) {
            single(first, count, forward, packets.submit(count, stream));
            return;
        }
        direction = forward;
        batch.spans[used] = {first, count, total};
        const long long j = first, length = count;
        const long long lo = (forward ? j : 1-j-length) + 2*used;
        if (!used || lo < begin) begin = lo;
        if (!used || lo+length > end) end = lo+length;
        total += count;
        if (++used == capacity) flush();
    }
    void flush() {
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
            if (capacity == 32)
                wave<32><<<(n+3)/4,128,0,stream>>>(matrix,n,p,bad,range,batch,used,direction,begin,end);
            else
                wave<16><<<(n+7)/8,128,0,stream>>>(matrix,n,p,bad,range,batch,used,direction,begin,end);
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
    if (capacity != 1 && (complex_z || (capacity != 16 && capacity != 32)))
        throw std::invalid_argument("Invalid STEQR transport capacity");
    return std::make_unique<Rows<false>>(n, n, complex_z, range, capacity);
}
std::unique_ptr<SteqrTransport> bdsqr_transport(size_t rows, size_t cols, bool complex_z, eigen_range range) {
    return std::make_unique<Rows<true>>(rows, cols, complex_z, range);
}
}
