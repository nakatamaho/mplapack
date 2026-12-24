// Private dd instantiation. No public BLAS dispatch inside the transaction.
#include <mpblas.h>
#include <mplapack.h>
#include <cfloat>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>
#ifdef __SSE__
#include <xmmintrin.h>
#endif
#include "dispatch.h"
#include "device.h"
#include "../common/Rinverse_cpu_blas.h"

extern decltype(Rsymv) Rsymv_reference_cpu;
extern decltype(Rsyr2) Rsyr2_reference_cpu;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Rsymv)>::type Rsymv_omp;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Rsyr2)>::type Rsyr2_omp;
extern decltype(Rdot) Rdot_reference_cpu;
extern bool Rdot_par(INTEGER, REAL *, INTEGER, REAL *, INTEGER, REAL &);
extern decltype(Rnrm2) Rnrm2_reference_cpu;
extern bool Rnrm2_omp(INTEGER, REAL *, INTEGER, REAL &);
static decltype(Raxpy) trd_axpy;
#define Raxpy trd_axpy
#undef SINGLEOROMP
#include "../../../mpblas/optimized/dd/Raxpy.cpp"

namespace {
REAL dot(INTEGER n, REAL *x, INTEGER ix, REAL *y, INTEGER iy) {
    REAL r;
    if (Rdot_par(n,x,ix,y,iy,r)) return r;
    return Rdot_reference_cpu(n,x,ix,y,iy);
}
REAL norm2_cpu(INTEGER n, REAL *x, INTEGER ix) {
    REAL r;
    if (Rnrm2_omp(n,x,ix,r)) return r;
    return Rnrm2_reference_cpu(n,x,ix);
}
template<class... Args> void tail_mv(Args... args) {
    if (!Rsymv_omp(args...)) Rsymv_reference_cpu(args...);
}
template<class... Args> void tail_update(Args... args) {
    if (!Rsyr2_omp(args...)) Rsyr2_reference_cpu(args...);
}
#define Rdot dot
#define Rnrm2 norm2_cpu
#define Rlarfg trd_larfg
#define Rsytd2 trd_tail
#define Rsymv tail_mv
#define Rsyr2 tail_update
#include "../../reference/Rlarfg.cpp"
#include "../../reference/Rsytd2.cpp"
#undef Rsymv

using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
struct panel {
    dd_trd::device *gpu;
    REAL *matrix;
    INTEGER ld, remaining;
    bool upper;
    double calls=0;
    void Rsymv(const char *u, INTEGER m, REAL alpha, REAL *a, INTEGER lda, REAL *v,
               INTEGER inc, REAL beta, REAL *w, INTEGER out_inc) {
        auto start=Clock::now();
        if (m!=--remaining || !Mlsame(u,upper?"U":"L") || lda!=ld ||
            a!=matrix+(upper?0:(ld-m)*(ld+1)) || inc!=1 || out_inc!=1 || alpha!=1 || beta!=0)
            throw "unexpected LATRD call";
        dd_trd::multiply(gpu,m,v,w);
        calls+=elapsed(start);
    }
#include "../../reference/Rlatrd.cpp"
};

bool one(const char *key, bool fallback=false) {
    auto s=std::getenv(key);
    return s ? !std::strcmp(s,"1") : fallback;
}
bool supported(INTEGER n) {
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || __FINITE_MATH_ONLY__ || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return false;
#else
    if (std::fegetround()!=FE_TONEAREST || (_mm_getcsr() & 0xe040) ||
        !one("MPLAPACK_DD_CUDA_NGPUS",true) || !one("MPLAPACK_DD_LAPACK_CUDA",true)) return false;
    for (auto key : {"MPLAPACK_MPBLAS_FAST", "MPLAPACK_LAPACK_FAST", "MPLAPACK_DD_GEMM_WINOGRAD_CUTOFF",
                     "MPLAPACK_DD_GEMM_OZAKI", "MPLAPACK_DD_CUDA_WINOGRAD_CUTOFF", "MPLAPACK_DD_CUDA_OZAKI",
                     "MPLAPACK_DD_CUDA_SLOPPY_ADD", "MPLAPACK_DD_CUDA_SLOPPY_MUL"}) {
        auto s=std::getenv(key);
        if (s && *s && std::strcmp(s,"0")) return false;
    }
    auto s=std::getenv("MPLAPACK_DD_SYTRD_CUDA_MIN");
    if (!s) return n>=129;
    char *end;
    long threshold=std::strtol(s,&end,10);
    return end!=s && !*end && threshold>=0 && threshold<=n;
#endif
}
bool valid(const REAL &v) { return std::isfinite(v.x[0]) && std::isfinite(v.x[1]); }
}

bool mplapack_dd_sytrd_resident(bool upper, INTEGER n, REAL *a, INTEGER lda, REAL *d, REAL *e, REAL *tau) {
    static_assert(sizeof(REAL)==16 && offsetof(REAL,x)==0 && std::is_trivially_copyable<REAL>::value);
    if (!one("MPLAPACK_DD_SYTRD_CUDA")) return false;
    bool verbose=one("MPLAPACK_DD_SYTRD_CUDA_VERBOSE");
    auto decline=[&](const char *why) {
        if (verbose) std::fprintf(stderr,"Rsytrd_dd_decline n=%ld reason=%s\n",long(n),why);
        return false;
    };
    constexpr INTEGER b=32;
    if (sizeof(long)<8 || sizeof(size_t)<8 || n<=b || n>32768 || lda<n || lda>PTRDIFF_MAX/16/n || !supported(n))
        return decline("policy");
    if (!dd_trd::fits(n)) return decline("memory/device");
    try {
        std::vector<REAL> A(n*n,REAL(0)), D(n), E(n), T(n), W(n*b,REAL(0));
        for (INTEGER j=0;j<n;++j) {
            for (INTEGER i=upper?0:j; i<(upper?j+1:n); ++i) {
                if (!valid(a[i+j*lda])) return decline("input");
                A[i+j*n]=a[i+j*lda];
            }
        }
        dd_trd::times times;
        std::unique_ptr<dd_trd::device,decltype(&dd_trd::destroy)> gpu(
            dd_trd::create(n,upper,verbose,A.data(),times),dd_trd::destroy);
        const char *u=upper?"U":"L";
        double panels=0;
        INTEGER r=n;
        for (;r>b;r-=b) {
            INTEGER base=upper?0:n-r, col=upper?r-b:base;
            REAL *p=A.data()+col*n;
            dd_trd::download(gpu.get(),col,b,p);
            panel step{gpu.get(),A.data(),n,r,upper};
            auto start=Clock::now();
            step.Rlatrd(u,r,b,A.data()+base*(n+1),n,E.data()+base,T.data()+base,W.data(),n);
            panels+=elapsed(start)-step.calls;
            if (step.remaining!=r-b) return decline("panel");
            dd_trd::update(gpu.get(),r-b,p,W.data());
            for (INTEGER j=col;j<col+b;++j) {
                A[j*(n+1)+(upper?-1:1)]=E[upper?j-1:j];
                D[j]=A[j*(n+1)];
            }
        }
        INTEGER base=upper?0:n-r, info=0;
        dd_trd::download(gpu.get(),base,r,A.data()+base*n);
        auto start=Clock::now();
        trd_tail(u,r,A.data()+base*(n+1),n,D.data()+base,E.data()+base,T.data()+base,info);
        double tail=elapsed(start);
        if (info) return decline("tail");
        for (auto v : {&A,&D,&E,&T}) for (const auto &x:*v) if (!valid(x)) return decline("arithmetic");
        for (INTEGER j=0;j<n;++j) {
            INTEGER row=upper?0:j;
            std::memcpy(a+j*lda+row,A.data()+j*n+row,sizeof(REAL)*(upper?j+1:n-j));
        }
        std::memcpy(d,D.data(),sizeof(REAL)*n);
        std::memcpy(e,E.data(),sizeof(REAL)*(n-1));
        std::memcpy(tau,T.data(),sizeof(REAL)*(n-1));
        if (verbose) std::fprintf(stderr,"Rsytrd_dd_resident n=%ld uplo=%s panels=%ld panel=%.6f exchange=%.6f symv=%.6f syr2k=%.6f upload=%.6f download=%.6f tail=%.6f\n",
            long(n),u,long((n-r)/b),panels,times.exchange,times.symv,times.syr2k,times.upload,times.download,tail);
        return true;
    } catch (...) { return decline("allocation/device"); }
}
