#include "../bdsqr_cuda_config.h"
#include <cuda_runtime_api.h>

// Instrument only the independent test oracle. Use reference BLAS even
// when the test process has GPU BLAS dispatch enabled.
namespace oracle {
unsigned paths = 0, sweeps = 0;
bool identity = false, nonidentity = false;
#ifdef MPLAPACK_BDSQR_COMPLEX
#define Clasr cpu_lasr
#define CRrot cpu_rot
#define CRscal cpu_scale
#define Cswap cpu_swap
#include "../../../reference/Clasr.cpp"
#include "../../../../mpblas/reference/CRrot.cpp"
#include "../../../../mpblas/reference/CRscal.cpp"
#include "../../../../mpblas/reference/Cswap.cpp"
#undef Clasr
#undef CRrot
#define Clasr(...) do { if (idir) { paths |= 1u << (2*(idir-1) + (shift != zero)); ++sweeps; } cpu_lasr(__VA_ARGS__); } while (0)
#define CRrot(a,b,c,d,e,f,g) do { if ((f) == one && (g) == zero) identity = true; else nonidentity = true; cpu_rot(a,b,c,d,e,f,g); } while (0)
#define Cbdsqr solve
#include "../../../reference/Cbdsqr.cpp"
#undef Cbdsqr
#undef Clasr
#undef CRrot
#undef CRscal
#undef Cswap
#else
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
#endif
}

// Force the real label-200 exit after a few full sweeps in both copies.
namespace limited {
#define iceil(...) INTEGER(0)
#ifdef MPLAPACK_BDSQR_COMPLEX
#define Cbdsqr cpu
#include "../../../reference/Cbdsqr.cpp"
#undef Cbdsqr
#else
#define Rbdsqr cpu
#include "../../../reference/Rbdsqr.cpp"
#undef Rbdsqr
#endif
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
size_t records, capacity;
#define MPLAPACK_BDSQR_TEST_HOOK() (++hits, late::records = ctx.log_events.size(), late::capacity = ctx.log_events.capacity())
#define BDSQR_ENTRY failing
#define Rlasq1 unfinished_dqds
#include "../bdsqr_cuda_dispatch.h"
#undef Rlasq1
#undef BDSQR_ENTRY
#undef MPLAPACK_BDSQR_TEST_HOOK
}

namespace {
void require(bool ok, const char *what) {
    if (!ok) { std::fprintf(stderr, BDSQR_STRING(BDSQR_DRIVER) " FAIL: %s\n", what); std::exit(1); }
}
using Vec = std::vector<REAL>;
size_t span(INTEGER rows, INTEGER cols, INTEGER ld) {
    return rows && cols ? size_t(cols - 1) * ld + rows : 1;
}
bool identical(const REAL &a, const REAL &b) {
    return !std::memcmp(a.x, b.x, sizeof(a.x));
}
#ifdef MPLAPACK_BDSQR_COMPLEX
bool identical(const COMPLEX &a, const COMPLEX &b) {
    return identical(a.real(), b.real()) && identical(a.imag(), b.imag());
}
#endif
struct Case {
    const char *side;
    INTEGER n, v, r, k, ldv, ldu, ldc, info = -99;
    Vec d, e;
    std::vector<BdsqrElement> vt, u, c;
    Vec w;
    Case(INTEGER order, int mask, const char *up = "U", bool narrow = false)
        : side(up), n(order), v(mask & 1 ? (narrow ? 5 : n+3) : 0), r(mask & 2 ? (narrow ? 5 : n+7) : 0), k(mask & 4 ? 5 : 0),
          ldv(v ? n+2 : 1), ldu(r ? r+3 : 1), ldc(k ? n+4 : 1), d(n ? n : 1), e(n > 1 ? (mask ? n-1 : n) : 1, REAL(.25)),
          vt(span(n,v,ldv)), u(span(r,n,ldu)), c(span(n,k,ldc)), w(n > 1 ? (mask ? 4*(n-1) : 4*n) : 1, REAL(-123.)) {
        for (INTEGER i = 0; i < n; ++i) d[i] = (i%3 ? 1. : -1.) * (2. + double(i)/n);
        for (auto a : {&vt,&u,&c}) for (size_t i = 0; i < a->size(); ++i) {
            REAL re = REAL(double(i%47+1))/REAL(13.);
            if (!(i%11)) for (double &limb : re.x) limb = -0.;
#ifdef MPLAPACK_BDSQR_COMPLEX
            (*a)[i] = COMPLEX(re, REAL(double(i%23)-12.)/REAL(17.));
#else
            (*a)[i] = re;
#endif
        }
    }
    template<class Fn> auto run(Fn fn) {
        return fn(side,n,v,r,k,d.data(),e.data(),vt.data(),ldv,u.data(),ldu,c.data(),ldc,w.data(),info);
    }
    void compare(const Case &b) const {
        require(info == b.info, "INFO");
        auto same = [](const auto &x, const auto &y, const char *name) {
            require(x.size() == y.size(), name);
            for (size_t i = 0; i < x.size(); ++i)
                if (!identical(x[i],y[i])) {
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
    const char *key = BDSQR_ENV "_WAVE";
    for (const char *mode : {"0", "1", ""}) {
        if (*mode) setenv(key, mode, 1);
        else unsetenv(key);
        Case gpu = x;
        require(gpu.run(BDSQR_PUBLIC_ENTRY),"expected true");
        cpu.compare(gpu);
    }
    dispatch.run(BDSQR_DRIVER);
    cpu.compare(dispatch);
}
void decline(Case x, bool fallback = true) {
    Case before = x;
    require(!x.run(BDSQR_PUBLIC_ENTRY),"expected false");
    x.compare(before);
    if (fallback) {
        before.run(oracle::solve);
        x.run(BDSQR_DRIVER);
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
    setenv(BDSQR_PREFIX "CUDA","1",1);
    setenv(BDSQR_PREFIX "CUDA_NGPUS","1",1);
    setenv(BDSQR_PREFIX "LAPACK_CUDA","1",1);
    Case x(17,7,"L");
#if !defined(QD_BF_ADD) || !defined(QD_BF_MUL) || !defined(QD_FMS) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0 || !defined(__SSE__) || (!defined(__i386__) && !defined(__x86_64__))
    decline(x);
    return 77;
#else
    int devices = 0;
    if (cudaGetDeviceCount(&devices) != cudaSuccess || !devices) return 77;
#ifdef MPLAPACK_BUILD_WITH_QD
    {
        // All n signs and all three swaps at every selection-sort step.
        Case worst(1025, 7, "L", true);
        worst.d[0] = -1.;
        for (INTEGER i = 1; i < worst.n; ++i) worst.d[i] = -double(worst.n + 1 - i);
        std::fill(worst.e.begin(), worst.e.end(), REAL(0.));
        require(!worst.run(late::failing), "forced replay failure");
        require(late::records == 4097 && late::capacity == 4097, "bounded replay storage");
        late::hits = 0;
        success(worst);
    }
    // Noncanonical one: LASR compares after renormalization and must not
    // touch signed zeros. ROT performs arithmetic even for this identity.
    REAL cs(1.), sn(0.);
    cs.x[1] = 0x1p-55;
    cs.x[2] = -cs.x[1];
    require(cs == REAL(1.), "renormalized identity");
    {
        auto rows = mplapack_rotations::make_rows<REAL, BdsqrElement>(1, 2);
        BdsqrElement a[] = {x.u[0], x.u[1]}, b[] = {a[0], a[1]};
        rows->upload(b);
        rows->sweep(0, 2, true, &cs, &sn);
        rows->download(b);
        require(identical(a[0], b[0]) && identical(a[1], b[1]), "identity LASR");
        oracle::cpu_rot(1, a, 1, a+1, 1, cs, sn);
        rows->adjacent(0, cs, sn);
        rows->download(b);
        require(identical(a[0], b[0]) && identical(a[1], b[1]), "identity ROT");
    }
#endif
    unsetenv(BDSQR_ENV);
    unsetenv(BDSQR_ENV "_MIN");
    decline(Case(63,3));
    decline(Case(64,7)); // NCC = 5
    success(Case(64,3));
    gate(BDSQR_ENV,"0","1",x);
    gate(BDSQR_PREFIX "CUDA","0","1",x);
    gate(BDSQR_ENV "_MIN","18","2",x);
    gate(BDSQR_PREFIX "LAPACK_CUDA","0","1",x);
    gate(BDSQR_PREFIX "CUDA_NGPUS","2","1",x);
    decline(Case(0,7));
    decline(Case(1,7));
    decline(Case(17,0));
    Case retry(17,0), qr(17,1); // Request VT to bypass dqds in the oracle.
    qr.run(oracle::solve);
    retry.run(late::BDSQR_DRIVER);
    require(late::retries == 1 && !late::hits && !retry.info && !qr.info,"INFO=2 CPU retry");
    require(retry.d == qr.d && std::equal(qr.e.begin(),qr.e.end(),retry.e.begin()),"retry QR result");
    Case invalid_side(5,7,"?");
    decline(invalid_side,false);
    invalid_side.run(late::BDSQR_DRIVER);
    require(late::invalid == 1 && invalid_side.info == -1,"invalid UPLO fallback");
    Case diagonal(9,7);
    std::fill(diagonal.e.begin(),diagonal.e.end(),REAL(0.));
    decline(diagonal);
    Case bad = x;
    bad.ldv = 1;
    decline(bad,false);
    bad.run(late::BDSQR_DRIVER);
    require(late::invalid == 9 && bad.info == -9,"invalid fallback");
    bad = x;
#ifdef MPLAPACK_BDSQR_COMPLEX
    bad.c.back().imag().x[1] = std::numeric_limits<double>::infinity();
#else
    bad.c.back().x[1] = std::numeric_limits<double>::infinity();
#endif
    decline(bad,false);
    Case before = x;
    require(!BDSQR_PUBLIC_ENTRY("U",x.n,x.v,x.r,x.k,x.d.data(),x.e.data(),x.vt.data(),x.ldv,x.u.data(),x.ldu,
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
    x.run(late::BDSQR_DRIVER);
    require(late::hits == 2,"late dispatcher");
    before.run(oracle::solve);
    before.compare(x);

    success(Case(71,7,"L")); // partial row groups, multiple packets and ROT boundaries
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
    std::puts(BDSQR_STRING(BDSQR_PUBLIC_ENTRY) " device PASS");
#endif
}
