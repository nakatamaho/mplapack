#ifndef MPLAPACK_BUILD_WITH_DD
#define MPLAPACK_BUILD_WITH_DD
#endif
#include <mpblas.h>
#include <mplapack.h>
#include <mpblas_dd_cuda.h>
#include <cuda_runtime_api.h>
#include "../resident_rotations.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
#define STEQR_TEST_MXCSR
#include <limits>
#include <xmmintrin.h>
#endif

// Test-only copies: exhaust the iteration budget on the first shifted
// sweep. Exercise the real partial-result path without a production switch.
#define Rlartg(...) (Rlartg(__VA_ARGS__), jtot = nmaxit)
#define Rsteqr limited_cpu
#include "../../../reference/Rsteqr.cpp"
#undef Rsteqr
#define Rsteqr_dd_cuda limited_gpu
#include "../Rsteqr_cuda_entry.cuh"
#undef Rsteqr_dd_cuda
#undef Rlartg

// Private dispatcher and entry: force failure after replay, before commit.
namespace late_failure {
int hits = 0;
#define MPLAPACK_STEQR_TEST_HOOK() (++hits)
#define Rsteqr_dd_cuda failing_entry
#include "../../../../mpblas/optimized/dd/cuda/Rsteqr.cpp"
#undef Rsteqr_dd_cuda
#undef MPLAPACK_STEQR_TEST_HOOK
}

namespace {
using Vec = std::vector<REAL>;
const char *enable = "MPLAPACK_DD_STEQR_CUDA";
const char *minimum = "MPLAPACK_DD_STEQR_CUDA_MIN";
void require(bool ok, const char *what) {
    if (!ok) { std::fprintf(stderr, "FAIL: %s\n", what); std::exit(1); }
}
void same(const Vec &a, const Vec &b, const char *name) {
    for (size_t i = 0; i < a.size(); ++i) if (std::memcmp(a[i].x, b[i].x, sizeof(a[i].x))) {
        std::fprintf(stderr, "%s[%zu]: CPU (%a,%a) GPU (%a,%a)\n", name, i,
                     a[i].x[0], a[i].x[1], b[i].x[0], b[i].x[1]);
        std::exit(1);
    }
}
void directions() {
    const INTEGER m = 65, n = 6;
    Vec a(m*n);
    for (int i = 0; i < m*n; ++i) a[i] = REAL(i+1, -1e-25);
    a[0] = REAL(-0., -0.);
    REAL c[] = {1., 0.6, 1., REAL(1., -1e-25), 0.};
    REAL s[] = {-0., -0.8, 0., 0., 1.};
    for (const char *dir : {"F", "B"}) {
        auto gpu = mplapack_rotations::make_dd(m, n);
        Vec b = a;
        gpu->upload(b.data());
        gpu->sweep(0, n, *dir == 'F', c, s);
        gpu->download(b.data());
        Rlasr("R", "V", dir, m, n, c, s, a.data(), m);
        same(a, b, dir);
    }
}
struct Case {
    INTEGER n, ld, info = -42;
    Vec d, e, z, work;
    Case(int k, bool split, double scale = 1.) : n(k), ld((k+2)|1), d(k), e(k), z(ld*k, -77.), work(2*k, -88.) {
        for (int i = 0; i < k; ++i) {
            d[i] = (split ? REAL(2., (i%5)*1e-24) : REAL(k-i, 1e-24)) * scale;
            e[i] = (split && (i == 1 || i%11 == 8)) ? REAL(0.) : REAL(0.125, -1e-23)*scale;
            for (int j = 0; j < k; ++j) z[i + j*ld] = REAL(1.+(i*7+j*17)%31, (i-j)*1e-26);
        }
    }
    bool entry(const char *mode = "V") {
        return Rsteqr_dd_cuda(mode,n,d.data(),e.data(),z.data(),ld,work.data(),info);
    }
    void dispatch() { Rsteqr("V",n,d.data(),e.data(),z.data(),ld,work.data(),info); }
    void compare(const Case &b) const {
        require(info == b.info, "info");
        same(d,b.d,"D"); same(e,b.e,"E"); same(z,b.z,"Z incl padding"); same(work,b.work,"WORK");
    }
};
void decline(Case x, const char *mode = "V") {
    Case before = x;
    require(!x.entry(mode), "unexpected true");
    before.compare(x);
}
void nonconvergence() {
    Case a(17,false), b = a;
    limited_cpu("V",a.n,a.d.data(),a.e.data(),a.z.data(),a.ld,a.work.data(),a.info);
    require(a.info > 0, "forced nonconvergence");
    require(limited_gpu("V",b.n,b.d.data(),b.e.data(),b.z.data(),b.ld,b.work.data(),b.info), "partial GPU solve");
    a.compare(b);
}
void run(Case x) {
    Case cpu = x;
    setenv(enable,"0",1);
    cpu.dispatch();
    require(cpu.info == 0, "CPU convergence");
    setenv(enable,"1",1);
    if (x.n == 1) { decline(x); x.dispatch(); }
    else require(x.entry(), "expected actual GPU solve");
    cpu.compare(x);
}
#ifdef STEQR_TEST_MXCSR
void mxcsr_fallback() {
    Case tiny(2,false);
    tiny.z[0] = REAL(std::numeric_limits<double>::min());
    tiny.z[tiny.ld] = REAL(std::numeric_limits<double>::denorm_min());
    run(tiny); // Confirm this rotation offloads in the default mode.
    const unsigned saved = _mm_getcsr();
    for (unsigned bit : {1u << 15, 1u << 6, 1u << 13}) { // FTZ, DAZ, round down
        Case cpu = tiny, dispatched = tiny;
        const unsigned mode = saved | bit;
        _mm_setcsr(mode);
        decline(tiny);
        require(_mm_getcsr() == mode, "MXCSR changed on decline");
        setenv(enable,"0",1);
        cpu.dispatch();
        setenv(enable,"1",1);
        _mm_setcsr(mode);
        dispatched.dispatch();
        _mm_setcsr(saved);
        require(cpu.info == 0, "MXCSR CPU convergence");
        cpu.compare(dispatched);
    }
}
#endif
}
int main() {
    setenv("MPLAPACK_DD_LAPACK_CUDA","1",1);
    setenv("MPLAPACK_DD_CUDA_NGPUS","1",1);
    setenv(minimum,"2",1);
#ifndef STEQR_TEST_MXCSR
    setenv(enable,"1",1);
    decline(Case(17,false));
    std::puts("Rsteqr unsupported host transactional decline PASS");
    return 0;
#endif
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || !count) return 77;
    directions();
    Case x(17,false), cpu = x;
    setenv(enable,"0",1);
    decline(x);
    cpu.dispatch();
    setenv(enable,"1",1);
    decline(x,"I"); decline(x,"N"); decline(x,"?");
    Case invalid = x;
    invalid.ld = 16;
    decline(invalid);
    Case diagonal = x;
    diagonal.e.assign(17,0.);
    decline(diagonal);
    setenv(minimum,"18",1);
    decline(x);
    setenv(minimum,"17",1);
    Case before = x;
    require(!late_failure::failing_entry("V",x.n,x.d.data(),x.e.data(),x.z.data(),x.ld,x.work.data(),x.info), "late decline");
    require(late_failure::hits == 1, "late failure reached");
    before.compare(x);
    late_failure::Rsteqr("V",x.n,x.d.data(),x.e.data(),x.z.data(),x.ld,x.work.data(),x.info);
    require(late_failure::hits == 2, "dispatcher reached late failure");
    cpu.compare(x);
    setenv(minimum,"2",1);
    for (int n : {1,2,3,17,64,65,200,513}) {
        std::printf("Rsteqr n=%d\n", n);
        run(Case(n,false)); run(Case(n,true));
    }
#ifdef STEQR_TEST_MXCSR
    mxcsr_fallback();
#endif
    nonconvergence();
    run(Case(17,false,1e180)); run(Case(17,false,1e-180));
    std::puts("Rsteqr dd device PASS");
}
