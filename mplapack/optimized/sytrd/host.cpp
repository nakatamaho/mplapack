// Private LATRD and tail instantiations. No public BLAS dispatch inside the transaction.
#include <mpblas.h>
#include <mplapack.h>
#include <cfloat>
#include "../common/eigen_cuda_policy.h"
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
#include "../../../mpblas/optimized/mpfr/cuda/org_bounds.h"
#ifdef MPLAPACK_BUILD_WITH_MPFR
#include "../../../mpblas/optimized/mpfr/cuda/sytrd_transport.h"
__attribute__((visibility("hidden"))) bool bdsqr_plan(INTEGER);
#endif
#ifndef TRD_EVENT
#define TRD_EVENT(event) ((void)0)
#endif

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
#if defined(MPLAPACK_BUILD_WITH_DD)
#include "../../../mpblas/optimized/dd/Raxpy.cpp"
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include "../../../mpblas/optimized/td/Raxpy.cpp"
#elif defined(MPLAPACK_BUILD_WITH_MPFR)
#include "../../../mpblas/optimized/mpfr/Raxpy.cpp"
#else
#include "../../../mpblas/optimized/qd/Raxpy.cpp"
#endif

#define TRD_CPU(fn) \
    extern decltype(fn) fn##_reference_cpu; \
    extern mplapack_solver_cpu_detail::boolean_result<decltype(fn)>::type fn##_omp; \
    template<class... Args> static void trd_##fn(Args... args) { \
        if (!fn##_omp(args...)) fn##_reference_cpu(args...); \
    }
TRD_CPU(Caxpy)
TRD_CPU(Chemv)
TRD_CPU(Cher2)
#ifdef MPLAPACK_BUILD_WITH_MPFR
TRD_CPU(Rsyr2k)
TRD_CPU(Cher2k)
#endif
#undef TRD_CPU
extern decltype(Cdotc) Cdotc_reference_cpu;
extern bool Cdotc_omp(INTEGER, COMPLEX *, INTEGER, COMPLEX *, INTEGER, COMPLEX &);
extern decltype(RCnrm2) RCnrm2_reference_cpu;
extern bool RCnrm2_omp(INTEGER, COMPLEX *, INTEGER, REAL &);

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

COMPLEX cdot(INTEGER n, COMPLEX *x, INTEGER ix, COMPLEX *y, INTEGER iy) {
    COMPLEX r;
    if (Cdotc_omp(n,x,ix,y,iy,r)) return r;
    return Cdotc_reference_cpu(n,x,ix,y,iy);
}
REAL cnorm(INTEGER n, COMPLEX *x, INTEGER ix) {
    REAL r;
    if (RCnrm2_omp(n,x,ix,r)) return r;
    return RCnrm2_reference_cpu(n,x,ix);
}
#define Cdotc cdot
#define RCnrm2 cnorm
#define Caxpy trd_Caxpy
#define Clarfg trd_clarfg
#define Chetd2 trd_tail
#define Chemv trd_Chemv
#define Cher2 trd_Cher2
#include "../../reference/Clarfg.cpp"
#include "../../reference/Chetd2.cpp"
#undef Chemv

using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
#ifdef MPLAPACK_BUILD_WITH_MPFR
#include "../../../mpblas/optimized/mpfr/cuda/panel_overlap.h"
#endif
template<class V> struct panel {
    TRD_NS::device<std::is_same_v<V,COMPLEX>> *gpu;
    V *matrix;
    INTEGER ld, remaining;
    bool upper;
    double calls=0;
#ifdef MPLAPACK_BUILD_WITH_MPFR
    PanelOverlap<V> overlap{};
    INTEGER initial = remaining;
    void short_mv(const char *op, INTEGER m, INTEGER n, V alpha, V *a, INTEGER lda,
                  V *x, INTEGER ix, V beta, V *y, INTEGER iy) {
        overlap.short_mv({op,m,n,alpha,a,lda,x,ix,beta,y,iy}, [this](V *dst) {
            auto start = Clock::now();
            TRD_NS::finish(gpu,remaining,dst);
            TRD_EVENT(multiply);
            calls += elapsed(start);
        });
    }
#pragma push_macro("Rgemv")
#pragma push_macro("Cgemv")
#undef Rgemv
#undef Cgemv
#define Rgemv short_mv
#define Cgemv short_mv
#endif
    void exchange(const char *u, INTEGER m, V alpha, V *a, INTEGER lda, V *v,
               INTEGER inc, V beta, V *w, INTEGER out_inc) {
        auto start=Clock::now();
        if (m!=--remaining || !Mlsame(u,upper?"U":"L") || lda!=ld ||
            a!=matrix+(upper?0:(ld-m)*(ld+1)) || inc!=1 || out_inc!=1 || alpha!=V(1) || beta!=V(0))
            throw "unexpected LATRD call";
#ifdef MPLAPACK_BUILD_WITH_MPFR
        TRD_NS::submit(gpu,m,v);
        // Upper LATRD skips the four GEMVs on the first column.
        if (overlap.enabled && !(upper && m == initial-1)) {
            overlap.begin(v,w);
            TRD_EVENT(pending);
            calls += elapsed(start);
            return;
        }
        TRD_NS::finish(gpu,m,w);
#else
        TRD_NS::multiply(gpu,m,v,w);
#endif
        TRD_EVENT(multiply);
        calls+=elapsed(start);
    }
#define Rsymv exchange
#define Chemv exchange
#include "../../reference/Rlatrd.cpp"
#include "../../reference/Clatrd.cpp"
#undef Chemv
#undef Rsymv
#ifdef MPLAPACK_BUILD_WITH_MPFR
#pragma pop_macro("Cgemv")
#pragma pop_macro("Rgemv")
#endif
};

bool one(const char *key, bool fallback=false) {
    auto s=std::getenv(key);
    return s ? !std::strcmp(s,"1") : fallback;
}
#ifdef MPLAPACK_BUILD_WITH_MPFR
bool supported(INTEGER n) {
    return mplapack_eigen_cuda::globals(TRD_ENV "CUDA_NGPUS", TRD_ENV "LAPACK_CUDA", false) && bdsqr_plan(n);
}
bool precise(const REAL &v) { return mpfr_get_prec(v.get_mpfr_t())==512; }
bool precise(const COMPLEX &v) {
    return mpfr_get_prec(mpc_realref(v.mpc_data()))==512 && mpfr_get_prec(mpc_imagref(v.mpc_data()))==512;
}
bool valid(const REAL &v) { return precise(v) && mpfr_number_p(v.get_mpfr_t()); }
bool valid(const COMPLEX &v) {
    return precise(v) && mpfr_number_p(mpc_realref(v.mpc_data())) && mpfr_number_p(mpc_imagref(v.mpc_data()));
}
#else
bool supported(INTEGER) {
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || __FINITE_MATH_ONLY__ || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return false;
#else
    if (std::fegetround()!=FE_TONEAREST || (_mm_getcsr() & 0xe040) ||
        !mplapack_eigen_cuda::globals(TRD_ENV "CUDA_NGPUS", TRD_ENV "LAPACK_CUDA", false)) return false;
    for (auto key : {"MPLAPACK_MPBLAS_FAST", "MPLAPACK_LAPACK_FAST", TRD_ENV "GEMM_WINOGRAD_CUTOFF",
                     TRD_ENV "GEMM_OZAKI", TRD_ENV "CUDA_WINOGRAD_CUTOFF", TRD_ENV "CUDA_OZAKI",
                     TRD_ENV "CUDA_SLOPPY_ADD", TRD_ENV "CUDA_SLOPPY_MUL"}) {
        auto s=std::getenv(key);
        if (s && *s && std::strcmp(s,"0")) return false;
    }
    return true;
#endif
}
bool valid(const REAL &v) {
    for (double x:v.x) if (!std::isfinite(x)) return false;
    return true;
}
bool valid(const COMPLEX &v) { return valid(v.real()) && valid(v.imag()); }
#endif
REAL diagonal(const REAL &v) { return v; }
REAL diagonal(const COMPLEX &v) { return v.real(); }
template<class T> bool finite_array(const std::vector<T> &a) {
    for (const auto &x:a) if (!valid(x)) return false;
    return true;
}
}

namespace TRD_NS {
template<class V> bool resident(bool upper, INTEGER n, V *a, INTEGER lda, REAL *d, REAL *e, V *tau) {
    constexpr bool C=std::is_same_v<V,COMPLEX>;
    const char *name=C?"Chetrd_" TRD_TYPE:"Rsytrd_" TRD_TYPE;
#ifndef MPLAPACK_BUILD_WITH_MPFR
    static_assert(sizeof(V)==sizeof(REAL)*(C?2:1) && std::is_trivially_copyable_v<V>);
    static_assert(sizeof(REAL)==TRD_LIMBS*8 && offsetof(REAL,x)==0 && std::is_trivially_copyable<REAL>::value);
#endif
    if (!mplapack_eigen_cuda::eligible(mplapack_eigen_cuda::Routine::sytrd, TRD_ENV "SYTRD_CUDA",
                                       TRD_ENV "SYTRD_CUDA_MIN", TRD_ENV "CUDA", n,0,0,0,C)) return false;
    bool verbose=one(TRD_ENV "SYTRD_CUDA_VERBOSE");
    auto decline=[&](const char *why) {
        if (verbose) std::fprintf(stderr,"%s_decline n=%ld reason=%s\n",name,long(n),why);
        return false;
    };
    constexpr INTEGER b=32;
    if (sizeof(long)<8 || sizeof(size_t)<8 || n<=b || n>32768 || lda<n || !mpfr_org::span(n,n,lda,sizeof(V)) || !supported(n))
        return decline("policy");
    mplapack_eigen_cuda::Attempt attempt;
    try {
#ifdef MPLAPACK_BUILD_WITH_MPFR
        std::lock_guard<std::mutex> lock(mplapack_mpfr_cuda_host::gpu_mutex());
        // Include limb allocations, packed transfer slab and panel BLAS staging.
        const size_t host=(sizeof(V)+(1+C)*128)*n*(n+36)+sizeof(Packed<C>)*n*128;
        for (INTEGER i=0;i<n;++i)
            if (!precise(d[i]) || (i+1<n && (!precise(e[i]) || !precise(tau[i])))) return decline("precision");
#else
        const size_t host=sizeof(V)*n*(n+36);
#endif
        if (!attempt.reserve(host, 0, verbose ? name : nullptr) || !fits<C>(n)) return decline("memory/device");
        std::vector<V> A;
        TRD_NS::times times;
        std::unique_ptr<device<C>,decltype(&destroy<C>)> gpu(create<C>(n,upper,verbose,times),destroy<C>);
        TRD_EVENT(allocation);
        A.resize(size_t(n)*n,V(0));
        std::vector<V> T(n,V(0)), W(n*b,V(0));
        std::vector<REAL> D(n), E(n,REAL(0));
        for (INTEGER j=0;j<n;++j) {
            for (INTEGER i=upper?0:j; i<(upper?j+1:n); ++i) {
#ifdef MPLAPACK_BUILD_WITH_MPFR
                if (!precise(a[i+j*lda]) || !in_range(a[i+j*lda],gpu->range)) return decline("input");
#else
                if (!valid(a[i+j*lda])) return decline("input");
#endif
                A[i+j*n]=a[i+j*lda];
            }
        }
        TRD_NS::upload(gpu.get(),A.data());
        TRD_EVENT(upload);
        const char *u=upper?"U":"L";
        double panels=0;
        INTEGER r=n;
        for (;r>b;r-=b) {
            INTEGER base=upper?0:n-r, col=upper?r-b:base;
            V *p=A.data()+col*n;
            TRD_NS::download(gpu.get(),col,b,p);
            TRD_EVENT(download);
            panel<V> step{gpu.get(),A.data(),n,r,upper};
            auto start=Clock::now();
            if constexpr (C) step.Clatrd(u,r,b,A.data()+base*(n+1),n,E.data()+base,T.data()+base,W.data(),n);
            else step.Rlatrd(u,r,b,A.data()+base*(n+1),n,E.data()+base,T.data()+base,W.data(),n);
            panels+=elapsed(start)-step.calls;
            if (step.remaining!=r-b) return decline("panel");
            TRD_NS::update(gpu.get(),r-b,p,W.data());
            TRD_EVENT(update);
            for (INTEGER j=col;j<col+b;++j) {
                A[j*(n+1)+(upper?-1:1)]=E[upper?j-1:j];
                D[j]=diagonal(A[j*(n+1)]);
            }
        }
        INTEGER base=upper?0:n-r, info=0;
        TRD_NS::download(gpu.get(),base,r,A.data()+base*n);
        TRD_EVENT(download);
        auto start=Clock::now();
        trd_tail(u,r,A.data()+base*(n+1),n,D.data()+base,E.data()+base,T.data()+base,info);
        double tail=elapsed(start);
        if (info) return decline("tail");
        if (!finite_array(A) || !finite_array(D) || !finite_array(E) || !finite_array(T)) return decline("arithmetic");
#ifdef MPLAPACK_BUILD_WITH_MPFR
        TRD_NS::check(gpu->cleanup());
        gpu.reset();
        // Swap owning scalars only after all fallible work has completed.
        auto commit=[](auto &x,auto &y) {
            if constexpr (std::is_same_v<decltype(x),REAL&>) mpfr_swap(x.get_mpfr_t(),y.get_mpfr_t());
            else mpc_swap(x.mpc_data(),y.mpc_data());
        };
        for (INTEGER j=0;j<n;++j) {
            for (INTEGER i=upper?0:j;i<(upper?j+1:n);++i) commit(a[i+j*lda],A[i+j*n]);
            commit(d[j],D[j]);
            if (j+1<n) { commit(e[j],E[j]); commit(tau[j],T[j]); }
        }
#else
        for (INTEGER j=0;j<n;++j) {
            INTEGER row=upper?0:j;
            std::memcpy(a+j*lda+row,A.data()+j*n+row,sizeof(V)*(upper?j+1:n-j));
        }
        std::memcpy(d,D.data(),sizeof(REAL)*n);
        std::memcpy(e,E.data(),sizeof(REAL)*(n-1));
        std::memcpy(tau,T.data(),sizeof(V)*(n-1));
#endif
        if (verbose) std::fprintf(stderr,"%s_resident n=%ld uplo=%s panels=%ld panel=%.6f exchange=%.6f symv=%.6f syr2k=%.6f upload=%.6f download=%.6f tail=%.6f\n",
            name,long(n),u,long((n-r)/b),panels,times.exchange,times.symv,times.syr2k,times.upload,times.download,tail);
        return true;
    } catch (...) { return decline("allocation/device"); }
}
template bool resident(bool,INTEGER,REAL *,INTEGER,REAL *,REAL *,REAL *);
template bool resident(bool,INTEGER,COMPLEX *,INTEGER,REAL *,REAL *,COMPLEX *);

#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(TRD_TEST_PROXY)
// On decline use the same CPU bindings, not recursive CUDA BLAS dispatch.
// In particular legacy complex BLAS can normalize signed zeros.
#define Rsymv tail_mv
#define Chemv trd_Chemv
#define Rsyr2k trd_Rsyr2k
#define Cher2k trd_Cher2k
#define Rlatrd cpu_rlatrd
#define Clatrd cpu_clatrd
#define Rsytrd cpu
#define Chetrd cpu
#include "../../reference/Rlatrd.cpp"
#include "../../reference/Clatrd.cpp"
#include "../../reference/Rsytrd.cpp"
#include "../../reference/Chetrd.cpp"
#endif
}
