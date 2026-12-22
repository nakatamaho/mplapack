#pragma once
#include <cuda_runtime.h>
#include <climits>
#include <cstdint>
#include <vector>
#include <stdexcept>
#include "resident_rotations.h"

namespace mplapack_rotations {
namespace {
template<class F> struct Pair { F c, s; };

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
        if (!Ops::eq(c, Ops::from_d(1)) || !Ops::eq(s, Ops::from_d(0))) {
            const F right = Ops::sub(Ops::mul(c, y), Ops::mul(s, x));
            x = Ops::add(Ops::mul(s, y), Ops::mul(c, x));
            y = right;
        }
        z[(Forward ? j : j + 1) * rows] = Forward ? x : y;
        carry = Forward ? y : x;
    }
    z[Forward ? count * rows : 0] = carry;
}

inline void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

template<class Ops, class Host> class ExpansionRows final : public Resident<Host> {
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
    ExpansionRows(size_t m, size_t n) : rows(m), cols(n) {}
    ExpansionRows(const ExpansionRows &) = delete;
    ~ExpansionRows() override {
        if (stream) cudaStreamSynchronize(stream);
        for (auto e : ready) if (e) cudaEventDestroy(e);
        if (device) cudaFree(device);
        if (matrix) cudaFree(matrix);
        if (ring) cudaFreeHost(ring);
        if (stream) cudaStreamDestroy(stream);
    }
    void upload(const Host *a) override {
        if (!rows || cols < 2 || rows > SIZE_MAX / cols / sizeof(F) ||
            cols > SIZE_MAX / depth / sizeof(Packet) || rows > INT_MAX)
            throw std::length_error("rotation dimensions");
        staging.resize(rows * cols);
        for (size_t i = 0; i < staging.size(); ++i) staging[i] = pack(a[i]);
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
        for (size_t j = 0; j < count; ++j) p[j] = {pack(c[j]), pack(s[j])};
        check(cudaMemcpyAsync(device, p, count * sizeof(Packet), cudaMemcpyHostToDevice, stream));
        check(cudaEventRecord(ready[slot], stream));
        slot = (slot + 1) % depth;
        const unsigned blocks = (rows + 31) / 32;
        F *base = matrix + first * rows;
        if (forward) rotate_rows<true, Ops><<<blocks, 32, 0, stream>>>(base, rows, count, device);
        else rotate_rows<false, Ops><<<blocks, 32, 0, stream>>>(base, rows, count, device);
        check(cudaGetLastError());
    }
    void drain() override { check(cudaStreamSynchronize(stream)); }
    void download(Host *a) override {
        check(cudaMemcpyAsync(staging.data(), matrix, staging.size() * sizeof(F), cudaMemcpyDeviceToHost, stream));
        drain();
        for (size_t i = 0; i < staging.size(); ++i)
            for (size_t q = 0; q < sizeof(staging[i].x)/sizeof(double); ++q) a[i].x[q] = staging[i].x[q];
    }
};
}
}
