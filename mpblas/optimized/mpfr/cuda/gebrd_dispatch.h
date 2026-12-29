// Compiled in the generic CPU dispatcher, not in the BMI2/ADX instance.
#include "mpfr_pack_cuda.h"
#include "mpfr_cuda_stack.h"
#include "sytrd_launch.h"
#include <mplapack_mpfr.h>
namespace frb512 {
__attribute__((visibility("hidden"))) void request_brd(bool);
}
namespace {
template <class V>
bool try_brd(mplapackint m, mplapackint n, V *a, mplapackint ld, mpfr_class *d, mpfr_class *e, V *q, V *p, V *w,
             mplapackint lw, mplapackint &info) {
    using namespace mplapack_eigen_cuda;
    constexpr bool z = std::is_same_v<V, mpc_class>;
    constexpr size_t bytes = z ? sizeof(mpfr_trd::Z) : sizeof(mpfr_trd::F);
    auto k = std::min(m, n);
    const char *name = z ? "Cgebrd" : "Rgebrd";
    if (k <= 128 || m > 32768 || n > 32768 || ld < m || size_t(ld) > PTRDIFF_MAX / sizeof(V) / n ||
        lw < std::max(m, n) || !a || !d || !e || !q || !p || !w || !flag("MPLAPACK_MPFR_GEBRD_CUDA") ||
        !eligible(Routine::gebrd, "MPLAPACK_MPFR_GEBRD_CUDA", "MPLAPACK_MPFR_GEBRD_CUDA_MIN", "MPLAPACK_MPFR_CUDA", k,
                  0, 0, 0, z) ||
        !globals("MPLAPACK_MPFR_CUDA_NGPUS", "MPLAPACK_MPFR_LAPACK_CUDA", false) || !bdsqr_plan(std::max(m, n)) ||
        iMlaenv_mpfr(1, name, " ", m, n, -1, -1) != 32 || iMlaenv_mpfr(3, name, " ", m, n, -1, -1) != 128 ||
        lw < (m + n) * iMlaenv_mpfr(2, name, " ", m, n, -1, -1))
        return false;
    // fcall checks data/output overlap. Include info here too.
    auto aliases = [&](auto *ptr, size_t count) {
        auto x = reinterpret_cast<uintptr_t>(ptr), y = reinterpret_cast<uintptr_t>(&info);
        size_t len = count * sizeof(*ptr);
        return x > UINTPTR_MAX - len || (x <= y ? y - x < len : x - y < sizeof(info));
    };
    if (aliases(a, (n - 1) * ld + m) || aliases(d, k) || aliases(e, k - 1) || aliases(q, k) || aliases(p, k) ||
        aliases(w, std::min(lw, 32 * (m + n))))
        return false;
    Attempt attempt;
    try {
        std::lock_guard<std::mutex> lock(mplapack_mpfr_cuda_host::gpu_mutex());
        size_t free, total;
        cudaDeviceProp prop;
        int id;
        // Charge fcall's matrix, workspace (32), packing buffer (at most
        // 32) and room for D/E/tau and range descriptors before staging.
        const bool verbose = flag("MPLAPACK_MPFR_GEBRD_CUDA_VERBOSE");
        if (!attempt.reserve(bytes * (size_t(m) * n + 80 * (m + n)), 0, verbose ? name : nullptr) || cudaGetDevice(&id) != cudaSuccess ||
            cudaGetDeviceProperties(&prop, id) != cudaSuccess || cudaMemGetInfo(&free, &total) != cudaSuccess ||
            !mplapack_mpfr_cuda::deduct_stack_growth(free, 8192, prop.multiProcessorCount,
                                                     prop.maxThreadsPerMultiProcessor) ||
            bytes * (2UL * m * n + 33UL * (m + n)) + sizeof(int) > free - free / 8)
            return false;
        // Scope the opt-in to this invocation, not the CPU retry. The
        // generated driver still performs its exact m*n*k work test.
        struct Request {
            Request() { frb512::request_brd(true); }
            ~Request() { frb512::request_brd(false); }
        } request;
        bool ok;
        if constexpr (z)
            ok = Cgebrd_freal(m, n, a, ld, d, e, q, p, w, lw, info);
        else
            ok = Rgebrd_freal(m, n, a, ld, d, e, q, p, w, lw, info);
        if (ok && verbose)
            std::fprintf(stderr, "%s_resident m=%ld n=%ld nb=%ld\n", name, long(m), long(n),
                         long(std::min(lw / (m + n), mplapackint(32))));
        return ok;
    } catch (...) {
        return false;
    }
}
} // namespace
#define BRD_DIRECT(NAME, V)                                                                                            \
    bool NAME(mplapackint m, mplapackint n, V *a, mplapackint ld, mpfr_class *d, mpfr_class *e, V *q, V *p, V *w,      \
              mplapackint lw, mplapackint &info) {                                                                     \
        return try_brd(m, n, a, ld, d, e, q, p, w, lw, info);                                                          \
    }
BRD_DIRECT(Rgebrd_mpfr_cuda, mpfr_class)
BRD_DIRECT(Cgebrd_mpfr_cuda, mpc_class)
#undef BRD_DIRECT
