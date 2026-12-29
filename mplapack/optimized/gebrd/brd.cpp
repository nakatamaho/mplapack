// Private CPU leaves for LABRD and GEBD2. Only the two long GEMVs per
// reflector pair see the device; no recursive public BLAS dispatch.
#include <mpblas.h>
#include <mplapack.h>
#include <cfloat>
#include "../common/eigen_cuda_policy.h"
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>
#ifdef __SSE__
#include <xmmintrin.h>
#endif
#include "device.h"
#include "dispatch.h"
#include "../common/Rinverse_cpu_blas.h"

extern decltype(Rnrm2) Rnrm2_reference_cpu;
extern bool Rnrm2_omp(INTEGER, REAL *, INTEGER, REAL &);
extern decltype(Rger) Rger_reference_cpu;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Rger)>::type Rger_omp;
static decltype(Raxpy) brd_axpy;
#define Raxpy brd_axpy
#undef SINGLEOROMP
#if defined(MPLAPACK_BUILD_WITH_DD)
#include "../../../mpblas/optimized/dd/Raxpy.cpp"
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include "../../../mpblas/optimized/td/Raxpy.cpp"
#else
#include "../../../mpblas/optimized/qd/Raxpy.cpp"
#endif

#define BRD_CPU(fn) \
    extern decltype(fn) fn##_reference_cpu; \
    extern mplapack_solver_cpu_detail::boolean_result<decltype(fn)>::type fn##_omp; \
    template<class... Args> static void brd_##fn(Args... args) { \
        if (!fn##_omp(args...)) fn##_reference_cpu(args...); \
    }
BRD_CPU(Caxpy)
BRD_CPU(Cgerc)
#undef BRD_CPU
extern decltype(RCnrm2) RCnrm2_reference_cpu;
extern bool RCnrm2_omp(INTEGER, COMPLEX *, INTEGER, REAL &);

namespace BRD_NS {
namespace {
REAL cnorm(INTEGER n, COMPLEX *x, INTEGER ix) {
    REAL r;
    if (RCnrm2_omp(n,x,ix,r)) return r;
    return RCnrm2_reference_cpu(n,x,ix);
}
REAL norm_cpu(INTEGER n,REAL *x,INTEGER inc) {
    REAL r;
    if (Rnrm2_omp(n,x,inc,r)) return r;
    return Rnrm2_reference_cpu(n,x,inc);
}
template<class... Args> void ger_cpu(Args... args) {
    if (!Rger_omp(args...)) Rger_reference_cpu(args...);
}
#define Rger ger_cpu
#define Rnrm2 norm_cpu
#define Rlarfg brd_larfg
#define Rlarf1f brd_larf
#define Rgebd2 brd_tail
#include "../../reference/Rlarfg.cpp"
#include "../../reference/Rlarf1f.cpp"
#include "../../reference/Rgebd2.cpp"
#undef Rgemv

#define Caxpy brd_Caxpy
#define Cgerc brd_Cgerc
#define RCnrm2 cnorm
#define Clarfg brd_clarfg
#define Clarf1f brd_clarf
#define Cgebd2 brd_tail
#include "../../reference/Clarfg.cpp"
#include "../../reference/Clarf1f.cpp"
#include "../../reference/Cgebd2.cpp"
#undef Cgemv

// Keep Clabrd's row conjugations (including restoration) and Clarfg's
// real beta on the host. Only the long, still pristine suffix is remote.
template<class V> struct panel {
    static constexpr bool C=std::is_same_v<V,COMPLEX>;
    device<C> *gpu;
    V *matrix;
    INTEGER m,n;
    int calls=0;
    void exchange(const char *op, INTEGER rows, INTEGER cols, V alpha, V *a, INTEGER ld,
                  V *v, INTEGER inc, V beta, V *y, INTEGER iy) {
        if (rows<=32 || cols<=32) {
            if constexpr (C) inverse_Cgemv_cpu(op,rows,cols,alpha,a,ld,v,inc,beta,y,iy);
            else inverse_Rgemv_cpu(op,rows,cols,alpha,a,ld,v,inc,beta,y,iy);
            return;
        }
        // LABRD only changes rows/columns strictly outside this suffix.
        // For upper, T/C includes the current row and N excludes it; for
        // lower, N includes the current column and T/C excludes it.
        bool trans=Mlsame(op,C?"C":"T");
        if ((!trans && !Mlsame(op,"N")) || ld!=m || rows>m || cols>n || a!=matrix+(m-rows)+(n-cols)*m ||
            alpha!=V(1) || beta!=V(0) || iy!=1 || inc!=(trans?1:m) || trans!=((m>=n)^(calls%2)))
            throw "unexpected LABRD call";
        multiply(gpu,trans,rows,cols,v,inc,y);
        ++calls;
    }
#define Clabrd reduce
#define Rlabrd reduce
#define Rgemv exchange
#define Cgemv exchange
#include "../../reference/Clabrd.cpp"
#undef Cgemv
#include "../../reference/Rlabrd.cpp"
#undef Rgemv
};

#define BRD BRD_ENV "GEBRD_CUDA"
bool one(const char *key,bool fallback=false) {
    auto s=std::getenv(key);
    return s ? !std::strcmp(s,"1") : fallback;
}
bool nonzero(const char *key) {
    auto s=std::getenv(key);
    return s && *s && std::strcmp(s,"0");
}
bool supported(bool complex_case) {
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || __FINITE_MATH_ONLY__ || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return false;
#else
    if (std::fegetround()!=FE_TONEAREST || (_mm_getcsr() & 0xe040) ||
        !mplapack_eigen_cuda::globals(BRD_ENV "CUDA_NGPUS", BRD_ENV "LAPACK_CUDA", false)) return false;
    if (complex_case && nonzero(BRD_ENV "CGEMM_WINOGRAD_CUTOFF")) return false;
    for (auto key : {"MPLAPACK_MPBLAS_FAST", "MPLAPACK_LAPACK_FAST", BRD_ENV "GEMM_WINOGRAD_CUTOFF",
                     BRD_ENV "GEMM_OZAKI",
                     BRD_ENV "CUDA_WINOGRAD_CUTOFF", BRD_ENV "CUDA_OZAKI",
                     BRD_ENV "CUDA_SLOPPY_ADD", BRD_ENV "CUDA_SLOPPY_MUL"}) {
        if (nonzero(key)) return false;
    }
    return true;
#endif
}
bool finite_value(const REAL &v) {
    for (double x:v.x) if (!std::isfinite(x)) return false;
    return true;
}
bool finite_value(const COMPLEX &v) { return finite_value(v.real()) && finite_value(v.imag()); }
template<class V> bool valid(const std::vector<V> &a) {
    for (auto &v:a) if (!finite_value(v)) return false;
    return true;
}
}

template<class V> bool resident(INTEGER m,INTEGER n,V *a,INTEGER lda,REAL *d,REAL *e,V *q,V *p) noexcept {
    constexpr bool C=std::is_same_v<V,COMPLEX>;
    static_assert(sizeof(V)==BRD_LIMBS*8*(C?2:1));
    INTEGER k=min(m,n);
    if (!mplapack_eigen_cuda::eligible(mplapack_eigen_cuda::Routine::gebrd, BRD, BRD "_MIN", BRD_ENV "CUDA", k,0,0,0,C) ||
        sizeof(long)<8 || sizeof(size_t)<8 || sizeof(INTEGER)<8 ||
        k<=128 || max(m,n)>32768 || lda<m || lda>PTRDIFF_MAX/INTEGER(sizeof(V))/n ||
        !supported(C)) return false;
    mplapack_eigen_cuda::Attempt attempt;
    bool verbose=one(BRD "_VERBOSE");
    if (!attempt.reserve(sizeof(V)*(size_t(m)*n + 36*(m+n)), 0, verbose ? BRD : nullptr)) return false;
    try {
        auto start=std::chrono::steady_clock::now();
        // Reserve device capacity before touching the private host matrix.
        std::vector<V> A, Q, P, W;
        std::vector<REAL> D, E;
        times t;
        std::unique_ptr<device<C>,decltype(&destroy<C>)> gpu(create<C>(m,n,verbose,t),destroy<C>);
        A.resize(m*n); D.resize(k); E.resize(k-1); Q.resize(k); P.resize(k); W.resize(32*(m+n));
        for (INTEGER j=0;j<n;j++) std::memcpy(A.data()+j*m,a+j*lda,m*sizeof(V));
        if (!valid(A)) return false;
        upload(gpu.get(),A.data());
        panel<V> lab{gpu.get(),A.data(),m,n};
        INTEGER o=0;
        for (;o<k-128;o+=32) {
            if (o) download(gpu.get(),o,false,A.data());
            lab.reduce(m-o,n-o,32,A.data()+o*(m+1),m,D.data()+o,E.data()+o,Q.data()+o,P.data()+o,
                       W.data(),m,W.data()+32*m,n);
            if (lab.calls!=64) return false;
            lab.calls=0;
            update(gpu.get(),o,A.data(),W.data());
            for (INTEGER j=o;j<o+32;j++) {
                A[j*(m+1)]=D[j];
                A[j*(m+1)+(m>=n?m:1)]=E[j];
            }
        }
        download(gpu.get(),o,true,A.data());
        INTEGER info=0;
        brd_tail(m-o,n-o,A.data()+o*(m+1),m,D.data()+o,E.data()+o,Q.data()+o,P.data()+o,W.data(),info);
        if (info || !valid(A) || !valid(D) || !valid(E) || !valid(Q) || !valid(P)) return false;
        gpu.reset();
        for (INTEGER j=0;j<n;j++) std::memcpy(a+j*lda,A.data()+j*m,m*sizeof(V));
        std::memcpy(d,D.data(),k*sizeof(REAL));
        std::memcpy(e,E.data(),(k-1)*sizeof(REAL));
        std::memcpy(q,Q.data(),k*sizeof(V));
        std::memcpy(p,P.data(),k*sizeof(V));
        if (verbose) std::fprintf(stderr,"%cgebrd_resident m=%ld n=%ld N_s=%g %c_s=%g N_Gterms_s=%g %c_Gterms_s=%g gemms_s=%g copies_s=%g total_s=%g\n",
            C?'C':'R',long(m),long(n),t.gemv[0],C?'C':'T',t.gemv[1],t.terms[0]*1e-9/t.gemv[0],C?'C':'T',t.terms[1]*1e-9/t.gemv[1],t.updates,t.transfers,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
        return true;
    } catch (...) {
        if (verbose) std::fprintf(stderr,"%cgebrd CUDA declined\n",C?'C':'R');
        return false;
    }
}
template bool resident(INTEGER,INTEGER,REAL *,INTEGER,REAL *,REAL *,REAL *,REAL *) noexcept;
template bool resident(INTEGER,INTEGER,COMPLEX *,INTEGER,REAL *,REAL *,COMPLEX *,COMPLEX *) noexcept;
}
