// Private CPU leaves for LABRD and GEBD2. Only the two long GEMVs per
// reflector pair see the device; no recursive public BLAS dispatch.
#include <mpblas.h>
#include <mplapack.h>
#include <cfloat>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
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
#include "../../../mpblas/optimized/dd/Raxpy.cpp"

namespace dd_brd {
namespace {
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

struct panel {
    device *gpu;
    REAL *matrix;
    INTEGER m,n;
    int calls=0;
    void exchange(const char *op, INTEGER rows, INTEGER cols, REAL alpha, REAL *a, INTEGER ld,
                  REAL *v, INTEGER inc, REAL beta, REAL *y, INTEGER iy) {
        if (rows<=32 || cols<=32) {
            inverse_Rgemv_cpu(op,rows,cols,alpha,a,ld,v,inc,beta,y,iy);
            return;
        }
        // LABRD only changes rows/columns strictly outside this suffix.
        // For upper, T includes the current row and N excludes it; for
        // lower, N includes the current column and T excludes it.
        bool trans=Mlsame(op,"T");
        if (ld!=m || rows>m || cols>n || a!=matrix+(m-rows)+(n-cols)*m ||
            alpha!=1 || beta!=0 || iy!=1 || inc!=(trans?1:m) || trans!=((m>=n)^(calls%2)))
            throw "unexpected LABRD call";
        multiply(gpu,trans,rows,cols,v,inc,y);
        ++calls;
    }
#define Rgemv exchange
#include "../../reference/Rlabrd.cpp"
#undef Rgemv
};

#define DD "MPLAPACK_DD_"
#define BRD DD "GEBRD_CUDA"
bool one(const char *key,bool fallback=false) {
    auto s=std::getenv(key);
    return s ? !std::strcmp(s,"1") : fallback;
}
bool supported(INTEGER k) {
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || __FINITE_MATH_ONLY__ || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return false;
#else
    if (std::fegetround()!=FE_TONEAREST || (_mm_getcsr() & 0xe040) ||
        !one(DD "CUDA_NGPUS",true) || !one(DD "LAPACK_CUDA",true)) return false;
    for (auto key : {"MPLAPACK_MPBLAS_FAST", "MPLAPACK_LAPACK_FAST", DD "GEMM_WINOGRAD_CUTOFF",
                     DD "GEMM_OZAKI", DD "CUDA_WINOGRAD_CUTOFF", DD "CUDA_OZAKI",
                     DD "CUDA_SLOPPY_ADD", DD "CUDA_SLOPPY_MUL"}) {
        auto s=std::getenv(key);
        if (s && *s && std::strcmp(s,"0")) return false;
    }
    auto s=std::getenv(BRD "_MIN");
    if (!s) return k>=129;
    char *end;
    long threshold=std::strtol(s,&end,10);
    return end!=s && !*end && threshold>=0 && threshold<=k;
#endif
}
using Array=std::vector<REAL>;
bool valid(const Array &a) {
    for (auto &v:a) for (double x:v.x) if (!std::isfinite(x)) return false;
    return true;
}
}

bool resident(INTEGER m,INTEGER n,REAL *a,INTEGER lda,REAL *d,REAL *e,REAL *q,REAL *p) noexcept {
    static_assert(sizeof(REAL)==16);
    INTEGER k=min(m,n);
    if (!one(BRD) || sizeof(long)<8 || sizeof(size_t)<8 || sizeof(INTEGER)<8 ||
        k<=128 || max(m,n)>32768 || lda<m || lda>PTRDIFF_MAX/INTEGER(sizeof(REAL))/n ||
        !supported(k)) return false;
    bool verbose=one(BRD "_VERBOSE");
    try {
        auto start=std::chrono::steady_clock::now();
        // Reserve device capacity before touching the private host matrix.
        Array A, D, E, Q, P, W;
        times t;
        std::unique_ptr<device,decltype(&destroy)> gpu(create(m,n,verbose,t),destroy);
        A.resize(m*n); D.resize(k); E.resize(k-1); Q.resize(k); P.resize(k); W.resize(32*(m+n));
        for (INTEGER j=0;j<n;j++) std::memcpy(A.data()+j*m,a+j*lda,m*sizeof(REAL));
        if (!valid(A)) return false;
        upload(gpu.get(),A.data());
        panel lab{gpu.get(),A.data(),m,n};
        INTEGER o=0;
        for (;o<k-128;o+=32) {
            if (o) download(gpu.get(),o,false,A.data());
            lab.Rlabrd(m-o,n-o,32,A.data()+o*(m+1),m,D.data()+o,E.data()+o,Q.data()+o,P.data()+o,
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
        for (INTEGER j=0;j<n;j++) std::memcpy(a+j*lda,A.data()+j*m,m*sizeof(REAL));
        std::memcpy(d,D.data(),k*sizeof(REAL));
        std::memcpy(e,E.data(),(k-1)*sizeof(REAL));
        std::memcpy(q,Q.data(),k*sizeof(REAL));
        std::memcpy(p,P.data(),k*sizeof(REAL));
        if (verbose) std::fprintf(stderr,"Rgebrd_resident m=%ld n=%ld N_s=%g T_s=%g N_Gterms_s=%g T_Gterms_s=%g gemms_s=%g copies_s=%g total_s=%g\n",
            long(m),long(n),t.gemv[0],t.gemv[1],t.terms[0]*1e-9/t.gemv[0],t.terms[1]*1e-9/t.gemv[1],t.updates,t.transfers,
            std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
        return true;
    } catch (...) {
        if (verbose) std::fputs("Rgebrd CUDA declined\n",stderr);
        return false;
    }
}
}
