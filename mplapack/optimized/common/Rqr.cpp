// CUDA only. Compile the reference panel graph with CPU-only bindings.
#include <mpblas.h>
#include <mplapack.h>
#include <cfloat>
#include <climits>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <type_traits>
#include <vector>
#ifdef __SSE__
#include <xmmintrin.h>
#endif
#include "Rqr_dispatch.h"
#include "Rqr_device.h"
#include "eigen_cuda_policy.h"
#include "Rinverse_cpu_blas.h"

extern decltype(Rger) Rger_reference_cpu;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Rger)>::type Rger_omp;
extern decltype(Rnrm2) Rnrm2_reference_cpu;
extern bool Rnrm2_omp(INTEGER, REAL *, INTEGER, REAL &);
static decltype(Raxpy) qr_axpy;
#define Raxpy qr_axpy
#undef SINGLEOROMP
#if defined(MPLAPACK_BUILD_WITH_DD)
#include "../../../mpblas/optimized/dd/Raxpy.cpp"
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include "../../../mpblas/optimized/td/Raxpy.cpp"
#else
#include "../../../mpblas/optimized/qd/Raxpy.cpp"
#endif
extern decltype(Cgerc) Cgerc_reference_cpu;
extern decltype(Caxpy) Caxpy_reference_cpu;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Cgerc)>::type Cgerc_omp;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Caxpy)>::type Caxpy_omp;
extern decltype(RCnrm2) RCnrm2_reference_cpu;
extern bool RCnrm2_omp(INTEGER, COMPLEX *, INTEGER, REAL &);
namespace {
template<class... Args> void qr_gerc(Args... args) {
    if (!Cgerc_omp(args...)) Cgerc_reference_cpu(args...);
}
template<class... Args> void qr_caxpy(Args... args) {
    if (!Caxpy_omp(args...)) Caxpy_reference_cpu(args...);
}
REAL qr_cnorm(INTEGER n, COMPLEX *x, INTEGER inc) {
    REAL result;
    if (RCnrm2_omp(n,x,inc,result)) return result;
    return RCnrm2_reference_cpu(n,x,inc);
}
#define Cgerc qr_gerc
#define Caxpy qr_caxpy
#define RCnrm2 qr_cnorm
#define Clarfg qr_clarfg
#define Clarf1f qr_clarf1f
#define Cgeqr2 qr_panel
#define Cung2r qr_generate
#define Clarft qr_triangular
#include "../../reference/Clarfg.cpp"
#include "../../reference/Clarf1f.cpp"
#include "../../reference/Cgeqr2.cpp"
#include "../../reference/Cung2r.cpp"
#include "../../reference/Clarft.cpp"
}
namespace {
template<class... Args> void qr_ger(Args... args) {
    if (!Rger_omp(args...)) Rger_reference_cpu(args...);
}
REAL qr_norm(INTEGER n, REAL *x, INTEGER inc) {
    REAL result;
    if (Rnrm2_omp(n,x,inc,result)) return result;
    return Rnrm2_reference_cpu(n,x,inc);
}
#define Rger qr_ger
#define Rnrm2 qr_norm
#define Rlarfg qr_larfg
#define Rlarf1f qr_larf1f
#define Rgeqr2 qr_panel
#define Rorg2r qr_generate
#define Rlarft qr_triangular
#include "../../reference/Rlarfg.cpp"
#include "../../reference/Rlarf1f.cpp"
#include "../../reference/Rgeqr2.cpp"
#include "../../reference/Rorg2r.cpp"
#include "../../reference/Rlarft.cpp"

using mplapack_qr::job;
using Clock = std::chrono::steady_clock;
template<class T> struct scratch { T *tau, *work; };

template<class T> bool panel(job &q, long i, bool generate) {
    auto &tmp = *static_cast<scratch<T> *>(q.context);
    T *a = static_cast<T *>(q.matrix) + i*(q.m+1);
    INTEGER info = 0;
    auto start = Clock::now();
    if (!q.form || generate) {
        if (q.form)
            qr_generate(q.m-i,q.b,q.b,a,q.m,tmp.tau+i,tmp.work,info);
        else
            qr_panel(q.m-i,q.b,a,q.m,tmp.tau+i,tmp.work,info);
        if (info) return false;
        q.times.panel += std::chrono::duration<double>(Clock::now()-start).count();
    }
    if (!generate) {
        start = Clock::now();
        qr_triangular("F","C",q.m-i,q.b,a,q.m,tmp.tau+i,static_cast<T *>(q.t),q.b);
        q.times.triangular += std::chrono::duration<double>(Clock::now()-start).count();
    }
    return true;
}

bool enabled(const char *name) {
    const char *s = std::getenv(name);
    return s && !std::strcmp(s,"1");
}
bool supported(INTEGER k, bool complex, bool form) {
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return false;
#else
    if (std::fegetround() != FE_TONEAREST || (_mm_getcsr() & 0xe040)) return false;
    const char *block = std::getenv("MPLAPACK_BLAS_BLOCK");
    if (block && *block && std::strcmp(block,"0") && std::strcmp(block,"1")) return false;
    using namespace mplapack_eigen_cuda;
    if (!eligible(form ? Routine::form : Routine::qr, QR_ENV "QR_CUDA", QR_ENV "QR_CUDA_MIN", QR_ENV "CUDA", k,0,0,0,complex) ||
        !globals(QR_ENV "CUDA_NGPUS", QR_ENV "LAPACK_CUDA", false)) return false;
    for (auto name : {"MPLAPACK_MPBLAS_FAST", QR_ENV "GEMM_WINOGRAD_CUTOFF",
                      QR_ENV "GEMM_OZAKI", QR_ENV "CUDA_WINOGRAD_CUTOFF",
                      QR_ENV "CUDA_OZAKI", QR_ENV "CUDA_SLOPPY_ADD", QR_ENV "CUDA_SLOPPY_MUL"}) {
        const char *s = std::getenv(name);
        if (s && *s && std::strcmp(s,"0")) return false;
    }
    // Cgemm's own cutoff cannot change a real factorization.
    if (complex) {
        const char *s = std::getenv(QR_ENV "CGEMM_WINOGRAD_CUTOFF");
        if (s && *s && std::strcmp(s,"0")) return false;
    }
    return true;
#endif
}
bool valid(const REAL &x) {
    for (double limb : x.x) if (!std::isfinite(limb)) return false;
    return true;
}
bool valid(const COMPLEX &x) { return valid(x.real()) && valid(x.imag()); }

// Cgemm_omp: no default blocked complex engine for QD types. cbk_go
// selects packed SIMD by work, otherwise split/reference (opposite CN order).
long simd_min() {
    const char *simd = std::getenv("MPLAPACK_BLAS_SIMD");
    if (simd && *simd && !std::strtol(simd,nullptr,10)) return LONG_MAX;
    const char *min = std::getenv("MPLAPACK_BLAS_OMP_MIN");
    return min && *min ? std::strtol(min,nullptr,10) : 32768;
}

template<class T> bool run(bool form, INTEGER m, INTEGER n, INTEGER k,
    T *a, INTEGER lda, T *tau, INTEGER b, INTEGER nx) try {
    constexpr bool complex = std::is_same<T,COMPLEX>::value;
    static_assert(sizeof(REAL)==QR_LIMBS*8 && offsetof(REAL,x)==0);
    static_assert(sizeof(COMPLEX)==2*sizeof(REAL) && std::is_trivially_copyable<T>::value);
    if (!supported(k,complex,form)) return false;
    // Conservative LP64 and grid limits. Only full panels with a nonempty
    // host tail; a different environment plan simply uses the old driver.
    if (sizeof(long)<8 || sizeof(size_t)<8 || m>65535 || n>65535 || lda<m ||
        k<=0 || k>m || k>n || (form ? n>m : k!=std::min(m,n)) ||
        b<2 || b>k || nx<b || nx>=k || lda>PTRDIFF_MAX/long(sizeof(T))/n) return false;
    // Charge the shadow, tau, work, T and pinned panel together. Own the
    // device allocation before staging; unwind it before clearing errors.
    const size_t host = (size_t(m)*n + k + n + b*b + m*b)*sizeof(T);
    const size_t device = (size_t(m)*n + 2*n*b + b*b)*sizeof(T);
    mplapack_eigen_cuda::Attempt attempt;
    const bool verbose = enabled(QR_ENV "QR_CUDA_VERBOSE");
    if (!attempt.reserve(host,device,verbose ? QR_ENV "QR_CUDA" : nullptr)) return false;
    mplapack_qr::storage mem;
    if (!mem.allocate(device)) return false;
    long split = ((k-nx-1)/b+1)*b;
    std::vector<T> matrix(size_t(m)*n,T(0)), taus(k), work(n), t(b*b,T(0));
    // ORGQR may have undefined R, diagonal and extra columns. Start from
    // positive zeros so all zeros above generated panels are already set.
    for (long j=0; j<(form?k:n); ++j) {
        if (form) {
            if (!valid(tau[j])) return false;
            taus[j]=tau[j];
        }
        for (long i=form?j+1:0; i<m; ++i) {
            if (!valid(a[i+j*lda])) return false;
            matrix[i+j*m]=a[i+j*lda];
        }
    }
    scratch<T> tmp{taus.data(),work.data()};
    job q{m,n,b,split,form,verbose,complex,simd_min(),matrix.data(),t.data(),&tmp,panel<T>,{}};
    INTEGER info=0;
    auto tail = [&] {
        auto start=Clock::now();
        T *last=matrix.data()+split*(m+1);
        if (form) qr_generate(m-split,n-split,k-split,last,m,taus.data()+split,work.data(),info);
        else qr_panel(m-split,n-split,last,m,taus.data()+split,work.data(),info);
        q.times.tail=std::chrono::duration<double>(Clock::now()-start).count();
        return info==0;
    };
    if (form && !tail()) return false;
    if (!resident(q,mem)) return false;
    if (!form && !tail()) return false;
    for (const T &x:matrix) if (!valid(x)) return false;
    for (const T &x:taus) if (!valid(x)) return false;
    for (long j=0; j<n; ++j) std::memcpy(a+j*lda,matrix.data()+j*m,m*sizeof(T));
    if (!form) std::memcpy(tau,taus.data(),k*sizeof(T));
    if (q.verbose) {
        const auto &s=q.times;
        std::fprintf(stderr,"%s_" QR_TYPE "_resident m=%ld n=%ld k=%ld b=%ld panels=%ld panel=%.6f T=%.6f upload=%.6f apply=%.6f download=%.6f tail=%.6f\n",
            complex?(form?"Cungqr":"Cgeqrf"):(form?"Rorgqr":"Rgeqrf"),long(m),long(n),long(k),long(b),split/b,s.panel,s.triangular,s.upload,s.apply,s.download,s.tail);
    }
    return true;
} catch (...) { return false; }
}

bool mplapack_qr_resident(bool form, INTEGER m, INTEGER n, INTEGER k,
    REAL *a, INTEGER lda, REAL *tau, INTEGER b, INTEGER nx) {
    return run(form,m,n,k,a,lda,tau,b,nx);
}

bool mplapack_qr_resident(bool form, INTEGER m, INTEGER n, INTEGER k,
    COMPLEX *a, INTEGER lda, COMPLEX *tau, INTEGER b, INTEGER nx) {
    return run(form,m,n,k,a,lda,tau,b,nx);
}
