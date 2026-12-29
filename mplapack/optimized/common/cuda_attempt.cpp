#include <cuda_runtime_api.h>
#include <cstdint>
#include "eigen_cuda_policy.h"
#include <atomic>

#include "cuda_host_memory.h"
namespace mplapack_eigen_cuda {
static std::atomic<size_t> staged{0};
#ifdef MPLAPACK_BUILD_WITH_MPFR
static constexpr size_t cap = size_t(3) << 30;
#else
static constexpr size_t cap = size_t(2) << 30;
#endif

Attempt::Attempt() : clean(cudaPeekAtLastError() == cudaSuccess) {}
Attempt::~Attempt() {
    if (held) staged.fetch_sub(held);
    // Outlive all streams and buffers, including on exceptional decline.
    if (clean) (void)cudaGetLastError();
}

static bool device_available() {
    // Visibility is fixed once the runtime initializes. Cache absence, not
    // transient errors; device selection and memory checks remain per call.
    static std::atomic<int> visible{-1};
    int count = visible.load(std::memory_order_relaxed);
    if (count < 0) {
        auto status = cudaGetDeviceCount(&count);
        if (status == cudaErrorNoDevice || status == cudaErrorInsufficientDriver) count = 0;
        else if (status != cudaSuccess) return false;
        visible.store(count, std::memory_order_relaxed);
    }
    return count > 0;
}

bool Attempt::reserve(size_t host, size_t device, const char *verbose_name, size_t limit) {
    if (!clean) return false;
    if (limit > cap) limit = cap;
    if (!host_fits(host, limit, std::nullopt, verbose_name)) return false;
    if (!device_available()) return false;
    size_t avail, total;
    if (device && (cudaMemGetInfo(&avail, &total) != cudaSuccess || device > avail - avail/8)) return false;
    if (!host_fits(host, limit, available_host_bytes(), verbose_name)) return false;
    size_t used = staged.load();
    do {
        if (!host_fits(host, cap - used, std::nullopt, verbose_name)) return false;
    } while (!staged.compare_exchange_weak(used, used + host));
    held = host;
    return true;
}

bool Attempt::rotations(size_t n, size_t element, size_t vt, size_t u, size_t c, const char *verbose_name) {
    // As for MPFR BDSQR, charge all live operands before staging. Bound
    // D/E/work and replay growth; largest packet is two qd4 and a flag.
    constexpr size_t linear = 512, packet = 72;
    if (!n || n > SIZE_MAX / linear) return false;
    size_t host = n * linear, device = 0;
    auto charge = [&](size_t lanes, size_t copies) {
        if (!lanes) return true;
        if (n > (SIZE_MAX-host) / (8*packet)) return false;
        host += n*8*packet;
        if (lanes > (SIZE_MAX-host) / copies / element / n) return false;
        host += lanes*n*element*copies;
        device += lanes*n*element + n*packet; // bounded by host
        return true;
    };
    return charge(vt,3) && charge(u,2) && charge(c,3) && reserve(host,device,verbose_name);
}
}
