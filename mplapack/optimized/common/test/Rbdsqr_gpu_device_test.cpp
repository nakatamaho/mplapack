#include "../bdsqr_cuda_config.h"
#include <cuda_runtime_api.h>

// Instrument only the independent test oracle. Use reference BLAS even
// when the test process has GPU BLAS dispatch enabled.
namespace oracle {
unsigned paths = 0, sweeps = 0;
bool identity = false, nonidentity = false;
#define Rlasr cpu_lasr
#define Rrot cpu_rot
#define Rscal cpu_scale
#define Rswap cpu_swap
#include "../../../reference/Rlasr.cpp"
#include "../../../../mpblas/reference/Rrot.cpp"
#include "../../../../mpblas/reference/Rscal.cpp"
#include "../../../../mpblas/reference/Rswap.cpp"
#undef Rlasr
#undef Rrot
#define Rlasr(...) do { if (idir) { paths |= 1u << (2*(idir-1) + (shift != zero)); ++sweeps; } cpu_lasr(__VA_ARGS__); } while (0)
#define Rrot(a,b,c,d,e,f,g) do { if ((f) == one && (g) == zero) identity = true; else nonidentity = true; cpu_rot(a,b,c,d,e,f,g); } while (0)
#define Rbdsqr solve
#include "../../../reference/Rbdsqr.cpp"
#undef Rbdsqr
#undef Rlasr
#undef Rrot
#undef Rscal
#undef Rswap
}

// Force the real label-200 exit after a few full sweeps in both copies.
namespace limited {
#define iceil(...) INTEGER(0)
#define Rbdsqr cpu
#include "../../../reference/Rbdsqr.cpp"
#undef Rbdsqr
#define BDSQR_ENTRY gpu
#include "../Rbdsqr_cuda_entry.cuh"
#undef BDSQR_ENTRY
#undef iceil
}
namespace late {
int hits = 0, invalid = 0, retries = 0;
// Return the input bidiagonal as unfinished dqds output in this dispatcher only.
void unfinished_dqds(INTEGER n, REAL *, REAL *e, REAL *, INTEGER &info) {
    ++retries;
    e[n-1] = 0.;
    info = 2;
}
// The normal error handler exits; intercept only in this private dispatcher.
void Mxerbla(const char *, INTEGER arg) { invalid = int(arg); }
#define MPLAPACK_BDSQR_TEST_HOOK() (++hits)
#define BDSQR_ENTRY failing
#define Rlasq1 unfinished_dqds
#include "../bdsqr_cuda_dispatch.h"
#undef Rlasq1
#undef BDSQR_ENTRY
#undef MPLAPACK_BDSQR_TEST_HOOK
}

namespace {
void require(bool ok, const char *what) {
    if (!ok) { std::fprintf(stderr, "Rbdsqr FAIL: %s\n", what); std::exit(1); }
}
using Vec = std::vector<REAL>;
size_t span(INTEGER rows, INTEGER cols, INTEGER ld) {
    return rows && cols ? size_t(cols - 1) * ld + rows : 1;
}
struct Case {
    const char *side;
    INTEGER n, v, r, k, ldv, ldu, ldc, info = -99;
    Vec d, e, vt, u, c, w;
    Case(INTEGER order, int mask, const char *up = "U")
        : side(up), n(order), v(mask & 1 ? n+3 : 0), r(mask & 2 ? n+7 : 0), k(mask & 4 ? 5 : 0),
          ldv(v ? n+2 : 1), ldu(r ? r+3 : 1), ldc(k ? n+4 : 1), d(n ? n : 1), e(n > 1 ? (mask ? n-1 : n) : 1, REAL(.25)),
          vt(span(n,v,ldv)), u(span(r,n,ldu)), c(span(n,k,ldc)), w(n > 1 ? (mask ? 4*(n-1) : 4*n) : 1, REAL(-123.)) {
        for (INTEGER i = 0; i < n; ++i) d[i] = (i%3 ? 1. : -1.) * (2. + double(i)/n);
        for (auto a : {&vt,&u,&c}) for (size_t i = 0; i < a->size(); ++i) {
            (*a)[i] = REAL(double(i%47+1))/REAL(13.);
            if (!(i%11)) { (*a)[i].x[0] = -0.; (*a)[i].x[1] = -0.; }
        }
    }
    template<class Fn> auto run(Fn fn) {
        return fn(side,n,v,r,k,d.data(),e.data(),vt.data(),ldv,u.data(),ldu,c.data(),ldc,w.data(),info);
    }
    void compare(const Case &b) const {
        require(info == b.info, "INFO");
        auto same = [](const Vec &x, const Vec &y, const char *name) {
            require(x.size() == y.size(), name);
            for (size_t i = 0; i < x.size(); ++i)
                if (std::memcmp(x[i].x,y[i].x,sizeof(x[i].x))) {
                    std::fprintf(stderr,"%s[%zu] differs\n",name,i);
                    require(false,name);
                }
        };
        same(d,b.d,"D"); same(e,b.e,"E"); same(vt,b.vt,"VT"); same(u,b.u,"U"); same(c,b.c,"C"); same(w,b.w,"WORK");
    }
};
void success(Case x) {
    Case cpu = x, dispatch = x;
    cpu.run(oracle::solve);
    require(!cpu.info,"oracle convergence");
    require(x.run(Rbdsqr_dd_cuda),"expected true");
    cpu.compare(x);
    dispatch.run(Rbdsqr);
    cpu.compare(dispatch);
}
void decline(Case x, bool fallback = true) {
    Case before = x;
    require(!x.run(Rbdsqr_dd_cuda),"expected false");
    x.compare(before);
    if (fallback) {
        before.run(oracle::solve);
        x.run(Rbdsqr);
        x.compare(before);
    }
}
void gate(const char *key, const char *bad, const char *good, const Case &x) {
    setenv(key,bad,1);
    decline(x);
    setenv(key,good,1);
}
}
int main() {
    setenv(BDSQR_ENV,"1",1);
    setenv(BDSQR_ENV "_MIN","2",1);
    setenv("MPLAPACK_DD_CUDA_NGPUS","1",1);
    setenv("MPLAPACK_DD_LAPACK_CUDA","1",1);
    Case x(17,7,"L");
#if !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0 || !defined(__SSE__) || (!defined(__i386__) && !defined(__x86_64__))
    decline(x);
    return 77;
#else
    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || !devices) return 77;
    gate(BDSQR_ENV,"0","1",x);
    gate(BDSQR_ENV "_MIN","18","2",x);
    gate("MPLAPACK_DD_LAPACK_CUDA","0","1",x);
    gate("MPLAPACK_DD_CUDA_NGPUS","2","1",x);
    decline(Case(0,7));
    decline(Case(1,7));
    decline(Case(17,0));
    Case retry(17,0), qr(17,1); // Request VT to bypass dqds in the oracle.
    qr.run(oracle::solve);
    retry.run(late::Rbdsqr);
    require(late::retries == 1 && !late::hits && !retry.info && !qr.info,"INFO=2 CPU retry");
    require(retry.d == qr.d && std::equal(qr.e.begin(),qr.e.end(),retry.e.begin()),"retry QR result");
    Case invalid_side(5,7,"?");
    decline(invalid_side,false);
    invalid_side.run(late::Rbdsqr);
    require(late::invalid == 1 && invalid_side.info == -1,"invalid UPLO fallback");
    Case diagonal(9,7);
    std::fill(diagonal.e.begin(),diagonal.e.end(),REAL(0.));
    decline(diagonal);
    Case bad = x;
    bad.ldv = 1;
    decline(bad,false);
    bad.run(late::Rbdsqr);
    require(late::invalid == 9 && bad.info == -9,"invalid fallback");
    bad = x;
    bad.c.back().x[1] = std::numeric_limits<double>::infinity();
    decline(bad,false);
    Case before = x;
    require(!Rbdsqr_dd_cuda("U",x.n,x.v,x.r,x.k,x.d.data(),x.e.data(),x.vt.data(),x.ldv,x.u.data(),x.ldu,
                            x.vt.data(),x.ldv,x.w.data(),x.info),"overlap");
    x.compare(before);
    // Use an isolated 2x2 for non-nearest arithmetic to avoid iterative QR.
    Case tiny(2,7);
    const auto saved = _mm_getcsr();
    for (unsigned bit : {15u,6u,13u}) {
        _mm_setcsr(saved | (1u << bit));
        decline(tiny);
        _mm_setcsr(saved);
    }
    require(!std::fesetround(FE_DOWNWARD),"set rounding");
    decline(tiny);
    require(!std::fesetround(FE_TONEAREST),"restore rounding");
    require(!x.run(late::failing) && late::hits == 1,"late false");
    before.compare(x);
    x.run(late::Rbdsqr);
    require(late::hits == 2,"late dispatcher");
    before.run(oracle::solve);
    before.compare(x);

    for (int mask = 1; mask <= 7; ++mask) for (auto side : {"U","L"}) success(Case(13,mask,side));
    for (bool reverse : {false,true}) for (bool small : {false,true}) {
        Case a(65,1);
        if (small) a.d.front() = 1.e-25;
        if (reverse) std::reverse(a.d.begin(),a.d.end());
        oracle::sweeps = 0;
        success(a);
        require(oracle::sweeps > 8,"ring wrap");
    }
    require(oracle::paths == 15,"both shifts in both directions");
    // No LASR event: lower conversion still writes A, and ROT alone qualifies.
    success(Case(2,1,"L"));
    Case split(17,7);
    split.e[1] = split.e[6] = split.e[14] = 0.;
    success(split);
    // Only the last block rotates. Equal negative minima exercise last-tie sorting.
    Case ties(6,7);
    ties.d = {REAL(-1.),REAL(4.),REAL(-1.),REAL(-0.),REAL(6.),REAL(3.)};
    std::fill_n(ties.e.begin(),4,REAL(0.));
    success(ties);
    oracle::identity = oracle::nonidentity = false;
    tiny.d[0] = tiny.d[1] = 0.;
    success(tiny);
    require(oracle::identity && oracle::nonidentity,"identity and nonidentity ROT");
    Case partial(33,7), cpu = partial;
    cpu.run(limited::cpu);
    require(cpu.info > 0 && partial.run(limited::gpu),"partial convergence commit");
    cpu.compare(partial);
    std::puts("Rbdsqr_dd_cuda device PASS");
#endif
}
