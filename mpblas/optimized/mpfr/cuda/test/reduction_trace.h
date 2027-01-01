// Test executable only: observe production dispatch, including calls from
// the Automake shared library. Inject CUDA failures before/after updates.
#include <dlfcn.h>
namespace trace {
struct Transfers {
    int sends = 0, verifies = 0, vectors = 0, panels = 0, fault = 0;
    bool injected = false;
};
static thread_local Transfers counts;
static cudaError_t fail() {
    counts.injected = true;
    return cudaSetDevice(-1);
}
} // namespace trace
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
