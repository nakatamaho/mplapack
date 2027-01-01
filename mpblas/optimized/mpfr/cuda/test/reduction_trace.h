// Test executable only: observe production dispatch, including calls from
// the Automake shared library. Inject CUDA failures before/after updates.
#include <dlfcn.h>
namespace trace {
struct Transfers {
    int sends = 0, verifies = 0, vectors = 0, panels = 0, fault = 0;
    bool injected = false, synced = false, released = false;
    // After an injected failure: synchronized, failed to, freed without.
    bool drained = false, drain_failed = false, freed_undrained = false;
};
static thread_local Transfers counts;
static cudaError_t fail() {
    counts.injected = true;
    return cudaSetDevice(-1);
}
constexpr int sync_error = 7, free_error = 8, pending_error = 9;
} // namespace trace
extern "C" cudaError_t cudaStreamSynchronize(cudaStream_t stream) {
    static auto sync = reinterpret_cast<decltype(&cudaStreamSynchronize)>(dlsym(RTLD_NEXT, "cudaStreamSynchronize"));
    auto status = sync(stream);
    auto &c = trace::counts;
    if (!stream && c.injected)
        (status == cudaSuccess ? c.drained : c.drain_failed) = true;
    if (!stream && status == cudaSuccess) {
        c.synced = true;
        if (c.fault == trace::sync_error) return trace::fail();
    }
    return status;
}
extern "C" cudaError_t cudaFree(void *p) {
    static auto release = reinterpret_cast<decltype(&cudaFree)>(dlsym(RTLD_NEXT, "cudaFree"));
    auto &c = trace::counts;
    if (p && c.injected && !c.drained) c.freed_undrained = true;
    auto status = release(p);
    if (p && status == cudaSuccess) {
        c.released = c.synced;
        if (c.fault == trace::free_error || (c.fault == 6 && c.panels >= 3)) return trace::fail();
    }
    return status;
}
extern "C" cudaError_t cudaMemcpy(void *to, const void *from, size_t bytes, cudaMemcpyKind kind) {
    static auto copy = reinterpret_cast<decltype(&cudaMemcpy)>(dlsym(RTLD_NEXT, "cudaMemcpy"));
    auto &c = trace::counts;
    if (kind == cudaMemcpyHostToDevice) {
        if (++c.sends == 1 && c.fault == 1)
            return trace::fail();
    } else if (kind == cudaMemcpyDeviceToHost) {
        if (bytes == sizeof(int)) {
            ++c.verifies;
            if ((c.verifies == 66 && c.fault == 3) || (c.verifies == 2 && c.fault == 5))
                return trace::fail();
        } else if (++c.vectors == 37 && c.fault == 2)
            return trace::fail();
    }
    return copy ? copy(to, from, bytes, kind) : cudaErrorUnknown;
}
extern "C" cudaError_t cudaMemcpy2D(void *to, size_t dst, const void *from, size_t src, size_t width, size_t height,
                                    cudaMemcpyKind kind) {
    static auto copy = reinterpret_cast<decltype(&cudaMemcpy2D)>(dlsym(RTLD_NEXT, "cudaMemcpy2D"));
    auto &c = trace::counts;
    if (kind == cudaMemcpyHostToDevice && c.fault == 1 && ++c.sends == 1)
        return trace::fail();
    if (kind == cudaMemcpyDeviceToHost && ++c.panels == 3 && c.fault == 4)
        return trace::fail();
    return copy ? copy(to, dst, from, src, width, height, kind) : cudaErrorUnknown;
}
