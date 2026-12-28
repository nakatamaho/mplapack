#pragma once
#include <cstddef>
#include "Rgemm_kernel_cuda.h"
#include <memory>

namespace mplapack_mpfr_cuda {
using Limb512 = real_t<512>;
struct Rotation512 { Limb512 c, s; int active; };
struct SteqrTransport {
    virtual ~SteqrTransport() = default;
    virtual void upload(const Limb512 *) = 0;
    virtual Rotation512 *acquire() = 0;
    virtual void apply(size_t first, size_t count, bool forward) = 0;
    virtual void drain() = 0;
    virtual void download(Limb512 *) = 0;
};
__attribute__((visibility("hidden"))) std::unique_ptr<SteqrTransport> steqr_transport(size_t n, bool complex_z, eigen_range);
__attribute__((visibility("hidden"))) std::unique_ptr<SteqrTransport> bdsqr_transport(size_t rows, size_t cols, bool complex_z, eigen_range);
}
