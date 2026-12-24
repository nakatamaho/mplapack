// dd CUDA only. Compile the reference panel graph with CPU-only bindings.
#include <mpblas.h>
#include <mplapack.h>
#include <cfloat>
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
#include "Rinverse_cpu_blas.h"

extern decltype(Rger) Rger_reference_cpu;
extern mplapack_solver_cpu_detail::boolean_result<decltype(Rger)>::type Rger_omp;
extern decltype(Rnrm2) Rnrm2_reference_cpu;
extern bool Rnrm2_omp(INTEGER, REAL *, INTEGER, REAL &);
static decltype(Raxpy) qr_axpy;
#define Raxpy qr_axpy
#undef SINGLEOROMP
#include "../../../mpblas/optimized/dd/Raxpy.cpp"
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
struct scratch { REAL *tau, *work; };

bool panel(job &q, long i, bool generate) {
    auto &tmp = *static_cast<scratch *>(q.context);
    REAL *a = static_cast<REAL *>(q.matrix) + i*(q.m+1);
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
        qr_triangular("F","C",q.m-i,q.b,a,q.m,tmp.tau+i,static_cast<REAL *>(q.t),q.b);
        q.times.triangular += std::chrono::duration<double>(Clock::now()-start).count();
    }
    return true;
}

bool enabled(const char *name) {
    const char *s = std::getenv(name);
    return s && !std::strcmp(s,"1");
}
bool supported(INTEGER k) {
#if !defined(__SSE2__) || FLT_EVAL_METHOD != 0 || defined(__FAST_MATH__) || !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS)
    return false;
#else
    if (std::fegetround() != FE_TONEAREST || (_mm_getcsr() & 0xe040)) return false;
    const char *devices = std::getenv("MPLAPACK_DD_CUDA_NGPUS");
    const char *lapack = std::getenv("MPLAPACK_DD_LAPACK_CUDA");
    if ((devices && std::strcmp(devices,"1")) || (lapack && std::strcmp(lapack,"1"))) return false;
    const char *min = std::getenv("MPLAPACK_DD_QR_CUDA_MIN");
    if (min) {
        char *end;
        long threshold = std::strtol(min,&end,10);
        if (end == min || *end || threshold < 0 || k < threshold) return false;
    } else if (k < 129) return false;
    for (auto name : {"MPLAPACK_MPBLAS_FAST", "MPLAPACK_DD_GEMM_WINOGRAD_CUTOFF",
                      "MPLAPACK_DD_GEMM_OZAKI", "MPLAPACK_DD_CUDA_WINOGRAD_CUTOFF",
                      "MPLAPACK_DD_CUDA_OZAKI", "MPLAPACK_DD_CUDA_SLOPPY_ADD", "MPLAPACK_DD_CUDA_SLOPPY_MUL"}) {
        const char *s = std::getenv(name);
        if (s && *s && std::strcmp(s,"0")) return false;
    }
    return true;
#endif
}
bool valid(const REAL &x) { return std::isfinite(x.x[0]) && std::isfinite(x.x[1]); }
}

bool mplapack_dd_qr_resident(bool form, INTEGER m, INTEGER n, INTEGER k,
    REAL *a, INTEGER lda, REAL *tau, INTEGER b, INTEGER nx) try {
    static_assert(sizeof(REAL)==16 && offsetof(REAL,x)==0 && std::is_trivially_copyable<REAL>::value);
    if (!enabled("MPLAPACK_DD_QR_CUDA") || !supported(k)) return false;
    // Conservative LP64 and grid limits. Only full panels with a nonempty
    // host tail; a different environment plan simply uses the old driver.
    if (sizeof(long)<8 || sizeof(size_t)<8 || m>65535 || n>65535 || lda<m ||
        k<=0 || k>m || k>n || (form ? n>m : k!=std::min(m,n)) ||
        b<2 || b>k || nx<b || nx>=k || lda>PTRDIFF_MAX/16/n) return false;
    if (!mplapack_qr::fits(m,n,b)) return false;
    long split = ((k-nx-1)/b+1)*b;
    std::vector<REAL> matrix(size_t(m)*n,REAL(0)), taus(k), work(n), t(b*b,REAL(0));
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
    scratch tmp{taus.data(),work.data()};
    job q{m,n,b,split,form,enabled("MPLAPACK_DD_QR_CUDA_VERBOSE"),matrix.data(),t.data(),&tmp,panel,{}};
    INTEGER info=0;
    auto tail = [&] {
        auto start=Clock::now();
        REAL *last=matrix.data()+split*(m+1);
        if (form) qr_generate(m-split,n-split,k-split,last,m,taus.data()+split,work.data(),info);
        else qr_panel(m-split,n-split,last,m,taus.data()+split,work.data(),info);
        q.times.tail=std::chrono::duration<double>(Clock::now()-start).count();
        return info==0;
    };
    if (form && !tail()) return false;
    if (!resident(q)) return false;
    if (!form && !tail()) return false;
    for (const REAL &x:matrix) if (!valid(x)) return false;
    for (const REAL &x:taus) if (!valid(x)) return false;
    for (long j=0; j<n; ++j) std::memcpy(a+j*lda,matrix.data()+j*m,m*sizeof(REAL));
    if (!form) std::memcpy(tau,taus.data(),k*sizeof(REAL));
    if (q.verbose) {
        const auto &s=q.times;
        std::fprintf(stderr,"%s_dd_resident m=%ld n=%ld k=%ld b=%ld panels=%ld panel=%.6f T=%.6f upload=%.6f apply=%.6f download=%.6f tail=%.6f\n",
            form?"Rorgqr":"Rgeqrf",long(m),long(n),long(k),long(b),split/b,s.panel,s.triangular,s.upload,s.apply,s.download,s.tail);
    }
    return true;
} catch (...) { return false; }
