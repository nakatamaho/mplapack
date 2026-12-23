#pragma once
#include <cuda_runtime.h>
#include <climits>
#include <cstdint>
#include <vector>
#include <type_traits>
#include <stdexcept>
#include "resident_rotations.h"

namespace mplapack_rotations {
namespace {
template<class F> struct Pair { F c, s; };
// qd::comparison_difference additionally renormalizes before testing zero.
// Evaluate that predicate once per pair with the actual host operators.
template<> struct Pair<mplapack_gemm::qd4> {
    mplapack_gemm::qd4 c, s;
    int active;
};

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
        const F c = packet[j].c, s = packet[j].s;
        bool active;
        if constexpr (std::is_same_v<F, mplapack_gemm::qd4>) active = packet[j].active;
        else active = !Ops::eq(c, Ops::from_d(1)) || !Ops::eq(s, Ops::from_d(0));
        if (active) {
            const F right = Ops::sub(Ops::mul(c, y), Ops::mul(s, x));
            x = Ops::add(Ops::mul(s, y), Ops::mul(c, x));
            y = right;
        }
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

inline void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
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
    static constexpr unsigned depth = 8;
    const size_t rows, cols;
    std::vector<F> staging;
    cudaStream_t stream = nullptr;
    cudaEvent_t ready[depth]{};
    F *matrix = nullptr;
    Packet *ring = nullptr, *device = nullptr;
    unsigned slot = 0;

    static F pack(const Host &a) {
        F f;
        for (size_t i = 0; i < sizeof(f.x)/sizeof(double); ++i) f.x[i] = a.x[i];
        return f;
    }
public:
    // Each column is a vector of independent real lanes, interleaved for Z complex.
    ExpansionRows(size_t m, size_t n) : rows(complex_z ? 2*m : m), cols(n) {
        if (m > INT_MAX) throw std::length_error("rotation rows");
    }
    ExpansionRows(const ExpansionRows &) = delete;
    ~ExpansionRows() override {
        if (stream) cudaStreamSynchronize(stream);
        for (auto e : ready) if (e) cudaEventDestroy(e);
        if (device) cudaFree(device);
        if (matrix) cudaFree(matrix);
        if (ring) cudaFreeHost(ring);
        if (stream) cudaStreamDestroy(stream);
    }
    void upload(const Element *a) override {
        if (!rows || cols < 2 || rows > SIZE_MAX / cols / sizeof(F) ||
            cols > SIZE_MAX / depth / sizeof(Packet) || rows > INT_MAX)
            throw std::length_error("rotation dimensions");
        staging.resize(rows * cols);
        for (size_t i = 0; i < staging.size(); ++i) {
            if constexpr (complex_z) staging[i] = pack(i % 2 ? a[i/2].imag() : a[i/2].real());
            else staging[i] = pack(a[i]);
        }
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        check(cudaMalloc(&matrix, staging.size() * sizeof(F)));
        check(cudaMalloc(&device, cols * sizeof(Packet)));
        check(cudaMallocHost(&ring, depth * cols * sizeof(Packet)));
        for (auto &e : ready) check(cudaEventCreateWithFlags(&e, cudaEventDisableTiming));
        check(cudaMemcpyAsync(matrix, staging.data(), staging.size() * sizeof(F), cudaMemcpyHostToDevice, stream));
        drain();
    }
    void sweep(size_t first, size_t width, bool forward, const Host *c, const Host *s) override {
        if (width < 2 || width > cols || first > cols - width) throw std::out_of_range("rotation sweep");
        const size_t count = width - 1;
        // Unrecorded events are complete. One stream orders reuse of device.
        check(cudaEventSynchronize(ready[slot]));
        Packet *p = ring + slot * cols;
        for (size_t j = 0; j < count; ++j) {
            if constexpr (std::is_same_v<F, mplapack_gemm::qd4>)
                p[j] = {pack(c[j]), pack(s[j]), c[j] != Host(1.) || s[j] != Host(0.)};
            else p[j] = {pack(c[j]), pack(s[j])};
        }
        check(cudaMemcpyAsync(device, p, count * sizeof(Packet), cudaMemcpyHostToDevice, stream));
        check(cudaEventRecord(ready[slot], stream));
        slot = (slot + 1) % depth;
        const unsigned blocks = (rows + 31) / 32;
        F *base = matrix + first * rows;
        if (forward) rotate_rows<true, Ops><<<blocks, 32, 0, stream>>>(base, rows, count, device);
        else rotate_rows<false, Ops><<<blocks, 32, 0, stream>>>(base, rows, count, device);
        check(cudaGetLastError());
    }
    void adjacent(size_t first, Host c, Host s) override {
        if (cols < 2 || first > cols - 2) throw std::out_of_range("adjacent rotation");
        rotate_adjacent<Ops><<<(rows + 31) / 32, 32, 0, stream>>>(matrix + first * rows, rows, pack(c), pack(s));
        check(cudaGetLastError());
    }
    void drain() override { check(cudaStreamSynchronize(stream)); }
    void download(Element *a) override {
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
std::unique_ptr<Resident<Scalar, Element>> make_rows(size_t rows, size_t cols) {
    return std::make_unique<ExpansionRows<typename RotationOps<Scalar>::type, Scalar, Element>>(rows, cols);
}
}
