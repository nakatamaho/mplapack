#pragma once
#include <cuda_runtime.h>
#include <climits>
#include <cstdint>
#include <vector>
#include <type_traits>
#include <stdexcept>
#include "resident_rotations.h"
#include "rotation_ring.cuh"
namespace mplapack_rotations {
namespace {
template<class F> struct Pair { F c, s; };
// qd::comparison_difference additionally renormalizes before testing zero.
// Evaluate that predicate once per pair with the actual host operators.
template<> struct Pair<mplapack_gemm::qd4> {
    mplapack_gemm::qd4 c, s;
    int active;
};

template<class Ops, class F>
__device__ void apply_pair(F &x, F &y, const Pair<F> &p) {
    const F c = p.c, s = p.s;
    bool active;
    if constexpr (std::is_same_v<F, mplapack_gemm::qd4>) active = p.active;
    else active = !Ops::eq(c, Ops::from_d(1)) || !Ops::eq(s, Ops::from_d(0));
    if (active) {
        const F right = Ops::sub(Ops::mul(c, y), Ops::mul(s, x));
        x = Ops::add(Ops::mul(s, y), Ops::mul(c, x));
        y = right;
    }
}

struct SweepSpan { size_t first, count, offset; };
struct Batch { SweepSpan spans[32]; };

// Eight independent rows per CTA. Each stage reads its predecessor's
// finalized column one tick later, keeping its own carry in registers.
// Pass through columns outside this sweep (the union may be wider).
template<class Ops, class F>
__global__ void window(F *z, size_t rows, const Pair<F> *pairs, Batch batch,
                       bool forward, size_t lo, size_t hi) {
    extern __shared__ double storage[];
    F *buf = reinterpret_cast<F *>(storage);
    const int id = threadIdx.x, stage = id / 8;
    const size_t row = size_t(blockIdx.x) * 8 + id % 8;
    const SweepSpan a = batch.spans[stage];
    const long long len = hi - lo;
    F carry{};
    for (long long t = 0; t < len + 2 * (blockDim.x / 8); ++t) {
        const long long j = t - 1 - 2 * stage;
        if (row < rows && j >= -1 && j <= len) {
            F v{};
            if (j < len) {
                if (stage) v = buf[((t+1)&1)*blockDim.x + id-8];
                else v = z[row + (forward ? lo+(j+1) : hi-(j+1))*rows];
            }
            if (j == -1) carry = v;
            else {
                F x = forward ? carry : v, y = forward ? v : carry;
                const size_t col = forward ? lo+j : hi-j;
                const size_t k = (forward ? col : col-1) - a.first;
                if (j < len && k < a.count) apply_pair<Ops>(x, y, pairs[a.offset+k]);
                const F out = forward ? x : y;
                carry = forward ? y : x;
                if (id+8 >= blockDim.x) z[row + col*rows] = out;
                else buf[(t&1)*blockDim.x + id] = out;
            }
        }
        // Opposite banks for input/output; include the inactive tail rows.
        __syncthreads();
    }
}

// Carry the one element shared with the next pair. An identity advances
// the carry too, without even adding zero (signed zeros matter).
template<bool Forward, class Ops, class F = typename Ops::F>
__global__ void rotate_rows(F *z, size_t rows, size_t count, const Pair<F> *packet) {
    const size_t row = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (row >= rows) return;
    z += row;
    F carry = z[Forward ? 0 : count * rows];
    for (size_t k = 0; k < count; ++k) {
        const size_t j = Forward ? k : count - 1 - k;
        F x = Forward ? carry : z[j * rows];
        F y = Forward ? z[(j + 1) * rows] : carry;
        apply_pair<Ops>(x, y, packet[j]);
        z[(Forward ? j : j + 1) * rows] = Forward ? x : y;
        carry = Forward ? y : x;
    }
    z[Forward ? count * rows : 0] = carry;
}

// BLAS ROT differs from LASR even for identity coefficients.
template<class Ops, class F>
__global__ void rotate_adjacent(F *z, size_t rows, F c, F s) {
    const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= rows) return;
    const F x = z[i], y = z[i + rows];
    const F t = Ops::add(Ops::mul(c, x), Ops::mul(s, y));
    z[i + rows] = Ops::sub(Ops::mul(c, y), Ops::mul(s, x));
    z[i] = t;
}

// Real * complex copies the complex operand and calls component *= real.
// dd_real::operator*= is NOT dd_real::bf_mul (nor dd_sloppy_mul).
template<class Ops> struct ComponentOps : Ops {
    using F = typename Ops::F;
    static __device__ F mul(const F &c, const F &x) {
        if constexpr (std::is_same_v<Ops, mplapack_gemm::dd_ops>) {
            double err;
            double p = mplapack_gemm::two_prod(x.x[0], c.x[0], err);
            err += c.x[1] * x.x[0] + c.x[0] * x.x[1];
            F out;
            out.x[0] = mplapack_gemm::quick_two_sum(p, err, out.x[1]);
            return out;
        } else {
            return Ops::mul(x, c);
        }
    }
};

template<class Base, class Host, class Element> class ExpansionRows final : public Resident<Host, Element> {
    static constexpr bool complex_z = !std::is_same_v<Host, Element>;
    using Ops = std::conditional_t<complex_z, ComponentOps<Base>, Base>;
    using F = typename Ops::F;
    using Packet = Pair<F>;
    RotationRing<Packet> packets;
    const size_t rows, cols, capacity;
    Packet *pending = nullptr;
    Batch batch{};
    size_t used = 0, total = 0, lo = 0, hi = 0;
    bool direction = false;

    void flush() {
        if (!used) return;
        const Packet *device = packets.submit(total, stream);
        if (used < 4 || total < 64) {
            for (size_t i = 0; i < used; ++i) {
                const auto &a = batch.spans[i];
                F *base = matrix + a.first * rows;
                const unsigned blocks = (rows + 31) / 32;
                if (direction) rotate_rows<true, Ops><<<blocks, 32, 0, stream>>>(base, rows, a.count, device+a.offset);
                else rotate_rows<false, Ops><<<blocks, 32, 0, stream>>>(base, rows, a.count, device+a.offset);
                check(cudaGetLastError());
            }
        } else {
            const unsigned threads = 8 * used;
            window<Ops><<<(rows+7)/8, threads, 2*threads*sizeof(F), stream>>>(matrix, rows, device, batch, direction, lo, hi);
            check(cudaGetLastError());
        }
        used = total = 0;
    }
    std::vector<F> staging;
    cudaStream_t stream = nullptr;
    F *matrix = nullptr;

    static F pack(const Host &a) {
        F f;
        for (size_t i = 0; i < sizeof(f.x)/sizeof(double); ++i) f.x[i] = a.x[i];
        return f;
    }
public:
    // Each column is a vector of independent real lanes, interleaved for Z complex.
    ExpansionRows(size_t m, size_t n, size_t depth) : rows(complex_z ? 2*m : m), cols(n), capacity(depth) {
        static_assert(sizeof(Packet) <= 72);
        if (!depth || depth > 32 || n > INT_MAX || m > INT_MAX) throw std::length_error("rotation rows");
    }
    ExpansionRows(const ExpansionRows &) = delete;
    ~ExpansionRows() override {
        if (stream) cudaStreamSynchronize(stream);
        if (matrix) cudaFree(matrix);
        if (stream) cudaStreamDestroy(stream);
    }
    void reserve() {
        if (!rows || cols < 2 || rows > SIZE_MAX / cols / sizeof(F) ||
            rows > INT_MAX)
            throw std::length_error("rotation dimensions");
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaMalloc(&matrix, rows * cols * sizeof(F)));
        packets.reserve(cols * capacity);
    }
    void upload(const Element *a) override {
        packets.init(cols * capacity, capacity == 1 ? 8 : 2);
        staging.resize(rows * cols);
        for (size_t i = 0; i < staging.size(); ++i) {
            if constexpr (complex_z) staging[i] = pack(i % 2 ? a[i/2].imag() : a[i/2].real());
            else staging[i] = pack(a[i]);
        }
        check(cudaMemcpyAsync(matrix, staging.data(), staging.size() * sizeof(F), cudaMemcpyHostToDevice, stream));
        drain();
    }
    void sweep(size_t first, size_t width, bool forward, const Host *c, const Host *s) override {
        if (width < 2 || width > cols || first > cols - width) throw std::out_of_range("rotation sweep");
        const size_t count = width - 1;
        if (used) {
            const auto &last = batch.spans[used-1];
            if (forward != direction || first > last.first + last.count + 8 ||
                last.first > first + count + 8 || count > 2*last.count + 8 ||
                last.count > 2*count + 8) flush();
        }
        if (!used) {
            pending = packets.acquire();
            direction = forward;
            lo = first;
            hi = first + count;
        }
        if (first < lo) lo = first;
        if (first + count > hi) hi = first + count;
        Packet *p = pending + total;
        for (size_t j = 0; j < count; ++j) {
            if constexpr (std::is_same_v<F, mplapack_gemm::qd4>)
                p[j] = {pack(c[j]), pack(s[j]), c[j] != Host(1.) || s[j] != Host(0.)};
            else p[j] = {pack(c[j]), pack(s[j])};
        }
        batch.spans[used++] = {first, count, total};
        total += count;
        if (used == capacity) flush();
    }
    void adjacent(size_t first, Host c, Host s) override {
        if (cols < 2 || first > cols - 2) throw std::out_of_range("adjacent rotation");
        flush();
        rotate_adjacent<Ops><<<(rows + 31) / 32, 32, 0, stream>>>(matrix + first * rows, rows, pack(c), pack(s));
        check(cudaGetLastError());
    }
    void drain() override { flush(); check(cudaStreamSynchronize(stream)); }
    void download(Element *a) override {
        flush();
        check(cudaMemcpyAsync(staging.data(), matrix, staging.size() * sizeof(F), cudaMemcpyDeviceToHost, stream));
        drain();
        for (size_t i = 0; i < staging.size(); ++i) {
            Host v;
            for (size_t q = 0; q < sizeof(staging[i].x)/sizeof(double); ++q) v.x[q] = staging[i].x[q];
            if constexpr (complex_z) (i % 2 ? a[i/2].imag() : a[i/2].real()) = v;
            else a[i] = v;
        }
    }
};
}

template<class Scalar> struct RotationOps;
template<class Scalar, class Element>
std::unique_ptr<Resident<Scalar, Element>> make_rows(size_t rows, size_t cols, size_t depth) {
    auto result = std::make_unique<ExpansionRows<typename RotationOps<Scalar>::type, Scalar, Element>>(rows, cols, depth);
    result->reserve();
    return result;
}
}
