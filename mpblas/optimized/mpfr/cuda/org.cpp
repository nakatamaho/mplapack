#include <mpblas.h>
#include <mplapack.h>
#include "mpfr_pack_cuda.h"
#include "mpfr_cuda_stack.h"
#include "sytrd_launch.h"
#include "org_bounds.h"
#include "../../../../mplapack/optimized/common/eigen_cuda_policy.h"
#include <cstdio>
#include <mutex>

__attribute__((visibility("hidden"))) bool bdsqr_plan(INTEGER);
namespace frb512 {
template<class V> __attribute__((visibility("hidden"))) bool form(char, INTEGER, INTEGER, INTEGER, V*, INTEGER, V*, V*);
}
namespace {

template<class V> bool resident(const char *name, char op, INTEGER m, INTEGER n, INTEGER k, V *a, INTEGER ld,
                                V *tau, V *work, INTEGER lw, INTEGER &info) {
    using namespace mplapack_eigen_cuda;
    constexpr bool z = std::is_same_v<V,COMPLEX>;
    constexpr size_t bytes = z ? sizeof(mpfr_trd::Z) : sizeof(mpfr_trd::F);
    INTEGER order = op == 'L' ? m : n;
    if (k <= 128 || k > order || order > std::min(m,n) || m > 32768 || n > 32768 || ld < m ||
        !a || !tau || !work || lw < order*32 ||
        !eligible(Routine::form,"MPLAPACK_MPFR_QR_CUDA","MPLAPACK_MPFR_QR_CUDA_MIN","MPLAPACK_MPFR_CUDA",
                  k,0,0,0,z) || !globals("MPLAPACK_MPFR_CUDA_NGPUS","MPLAPACK_MPFR_LAPACK_CUDA",false) ||
        mpfr_get_emin() > -512 || mpfr_get_emax() < 54 || !bdsqr_plan(order) || iMlaenv(1,name," ",m,n,k,-1)!=32 || iMlaenv(3,name," ",m,n,k,-1)!=128)
        return false;
    const size_t matrix = mpfr_org::span(m,n,ld,sizeof(V));
    // At most 32768 per side: these element counts fit even 32-bit size_t.
    const size_t area = size_t(m)*n, sum = size_t(m)+n;
    const size_t host = area + 80*sum, device = 2*area + 33*sum;
    if (!matrix || host > SIZE_MAX/bytes || device > (SIZE_MAX-sizeof(int))/bytes ||
        size_t(order)*32 > PTRDIFF_MAX/sizeof(V)) return false;
    struct Span { const void *p; size_t bytes; };
    Span spans[] = {{a,matrix}, {tau,size_t(k)*sizeof(V)}, {work,size_t(order)*32*sizeof(V)}, {&info,sizeof(info)}};
    for (auto &s : spans) {
        auto x = reinterpret_cast<uintptr_t>(s.p);
        if (x > UINTPTR_MAX-s.bytes) return false;
        for (auto &t : spans) {
            auto y = reinterpret_cast<uintptr_t>(t.p);
            if (&s != &t && y >= x && y-x < s.bytes) return false;
        }
    }
    Attempt attempt;
    try {
        std::lock_guard<std::mutex> lock(mplapack_mpfr_cuda_host::gpu_mutex());
        size_t free, total;
        cudaDeviceProp prop;
        int id;
        if (!attempt.reserve(bytes*host) || cudaGetDevice(&id)!=cudaSuccess ||
            cudaGetDeviceProperties(&prop,id)!=cudaSuccess || cudaMemGetInfo(&free,&total)!=cudaSuccess ||
            !mplapack_mpfr_cuda::deduct_stack_growth(free,8192,prop.multiProcessorCount,prop.maxThreadsPerMultiProcessor) ||
            bytes*device + sizeof(int) > free-free/8 || !frb512::form(op,m,n,k,a,ld,tau,work))
            return false;
        info = 0;
        const char *verbose = std::getenv("MPLAPACK_MPFR_QR_CUDA_VERBOSE");
        if (verbose && !std::strcmp(verbose,"1")) std::fprintf(stderr,"%s_resident %ld %ld %ld\n",name,long(m),long(n),long(k));
        return true;
    } catch (...) { return false; }
}
} // namespace

// Optional test observer at the publication/fallback boundary.
extern "C" void mplapack_mpfr_org_trace(bool) __attribute__((weak));
#define FORM(NAME,V,OP) \
extern decltype(NAME) NAME##_mpfr_fallback; \
void NAME(INTEGER m, INTEGER n, INTEGER k, V *a, INTEGER ld, V *tau, V *work, INTEGER lw, INTEGER &info) { \
    bool done = resident(#NAME,OP,m,n,k,a,ld,tau,work,lw,info); \
    if (mplapack_mpfr_org_trace) mplapack_mpfr_org_trace(done); \
    if (!done) NAME##_mpfr_fallback(m,n,k,a,ld,tau,work,lw,info); \
}
FORM(Rorgqr,REAL,'Q')
FORM(Rorglq,REAL,'L')
FORM(Rorgql,REAL,'B')
FORM(Cungqr,COMPLEX,'Q')
FORM(Cunglq,COMPLEX,'L')
FORM(Cungql,COMPLEX,'B')
#undef FORM
