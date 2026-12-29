#pragma once
#include <cuda_runtime.h>
#include <cstdint>
#include <stdexcept>

namespace mplapack_rotations {
namespace {
inline void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

// One device packet, ordered against the kernels by the caller's stream.
// Destroy after synchronizing that stream, even on an exceptional exit.
template<class Packet> class RotationRing {
    static constexpr unsigned depth = 8;
    cudaEvent_t ready[depth]{};
    Packet *ring = nullptr, *device = nullptr;
    unsigned slot = 0, slots = depth;
    size_t stride = 0;
public:
    RotationRing() = default;
    RotationRing(const RotationRing &) = delete;
    ~RotationRing() {
        for (auto e : ready) if (e) cudaEventDestroy(e);
        if (device) cudaFree(device);
        if (ring) cudaFreeHost(ring);
    }
    void reserve(size_t cols) {
        if (cols > SIZE_MAX / depth / sizeof(Packet)) throw std::length_error("rotation packet");
        stride = cols;
        check(cudaMalloc(&device, cols * sizeof(Packet)));
    }
    void init(size_t cols, unsigned count = depth) {
        if (!count || count > depth) throw std::length_error("rotation slots");
        slots = count;
        if (!device) reserve(cols); // MPFR uses the single-step interface
        check(cudaMallocHost(&ring, slots * cols * sizeof(Packet)));
        for (unsigned i = 0; i < slots; ++i) check(cudaEventCreateWithFlags(&ready[i], cudaEventDisableTiming));
    }
    Packet *acquire() {
        check(cudaEventSynchronize(ready[slot]));
        return ring + slot * stride;
    }
    Packet *submit(size_t count, cudaStream_t stream) {
        if (count > stride) throw std::length_error("rotation count");
        check(cudaMemcpyAsync(device, ring + slot * stride, count * sizeof(Packet), cudaMemcpyHostToDevice, stream));
        check(cudaEventRecord(ready[slot], stream));
        slot = (slot + 1) % slots;
        return device;
    }
};
}
}
