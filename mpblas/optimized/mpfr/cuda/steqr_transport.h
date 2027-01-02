#pragma once
#include <cstddef>
#include "Rgemm_kernel_cuda.h"
#include <memory>

namespace mplapack_mpfr_cuda {
using Limb512 = real_t<512>;
struct Rotation512 { Limb512 c, s; int active; };
struct SteqrStats {
    size_t batches = 0, waves = 0, window_waves = 0, waits = 0;
    double wait = 0, drain = 0;
};
struct SteqrTransport {
    SteqrStats stats;
    virtual ~SteqrTransport() = default;
    virtual void upload(const Limb512 *) = 0;
    virtual Rotation512 *acquire(size_t first = 0, size_t count = 0, bool forward = false) = 0;
    virtual void apply(size_t first, size_t count, bool forward) = 0;
    virtual void flush() = 0;
    virtual void drain() = 0;
    virtual void download(Limb512 *) = 0;
};
__attribute__((visibility("hidden"))) std::unique_ptr<SteqrTransport> steqr_transport(size_t n, bool complex_z, eigen_range, unsigned capacity);
__attribute__((visibility("hidden"))) std::unique_ptr<SteqrTransport> bdsqr_transport(size_t rows, size_t cols, bool complex_z, eigen_range, unsigned capacity);
}
