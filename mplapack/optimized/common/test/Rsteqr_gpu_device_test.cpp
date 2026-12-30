#include "../steqr_cuda_config.h"
#include <cuda_runtime_api.h>
#include "../resident_rotations.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <limits>
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
#define STEQR_TEST_MXCSR
#include <xmmintrin.h>
#endif

// Test-only copies: exhaust the iteration budget on the first shifted
// sweep. Exercise the real partial-result path without a production switch.
#define Rlartg(...) (Rlartg(__VA_ARGS__), jtot = nmaxit)
#ifdef MPLAPACK_STEQR_COMPLEX
#define Csteqr limited_cpu
#include "../../../reference/Csteqr.cpp"
#undef Csteqr
#else
#define Rsteqr limited_cpu
#include "../../../reference/Rsteqr.cpp"
#undef Rsteqr
#endif
#define STEQR_ENTRY limited_gpu
#include "../Rsteqr_cuda_entry.cuh"
#undef STEQR_ENTRY
#undef Rlartg

// Private dispatcher and entry: force failure after replay, before commit.
namespace late_failure {
int hits = 0;
#define MPLAPACK_STEQR_TEST_HOOK() (++hits)
#define STEQR_ENTRY failing_entry
#include "../steqr_cuda_dispatch.h"
#undef STEQR_ENTRY
#undef MPLAPACK_STEQR_TEST_HOOK
}

namespace {
using Vec = std::vector<REAL>;
using Matrix = std::vector<SteqrElement>;
REAL expansion(double hi, double lo) {
    REAL x(hi);
    x.x[1] = lo;
    return x;
}
SteqrElement element(double hi, double lo) {
#ifdef MPLAPACK_STEQR_COMPLEX
    return COMPLEX(expansion(hi, lo), expansion(-hi * 0.75, lo * 0.25));
#else
    return expansion(hi, lo);
#endif
}
const char *enable = STEQR_ENV "STEQR_CUDA";
const char *minimum = STEQR_ENV "STEQR_CUDA_MIN";
void require(bool ok, const char *what) {
    if (!ok) { std::fprintf(stderr, "FAIL: %s\n", what); std::exit(1); }
}
void compare_scalar(const REAL &a, const REAL &b, const char *name, size_t i) {
    for (size_t k = 0; k < sizeof(a.x)/sizeof(double); ++k) {
        if (std::memcmp(&a.x[k], &b.x[k], sizeof(double))) {
            std::fprintf(stderr, "%s[%zu] limb %zu: CPU %a GPU %a\n", name, i, k, a.x[k], b.x[k]);
            std::exit(1);
        }
    }
}
void same(const Vec &a, const Vec &b, const char *name) {
    for (size_t i = 0; i < a.size(); ++i) compare_scalar(a[i], b[i], name, i);
}
#ifdef MPLAPACK_STEQR_COMPLEX
void same(const Matrix &a, const Matrix &b, const char *name) {
    for (size_t i = 0; i < a.size(); ++i) {
        compare_scalar(a[i].real(), b[i].real(), name, i);
        compare_scalar(a[i].imag(), b[i].imag(), "imag", i);
    }
}
#endif
void directions() {
    const INTEGER m = 65, n = 6;
    Matrix a(m*n);
    for (int i = 0; i < m*n; ++i) a[i] = element(i+1, -1e-25);
    a[0] = element(-0., -0.);
    a[m] = element(0., -0.);
    a[2*m] = element(-0., 0.);
    // Dense low limbs exercise operand order and compound multiplication.
    a[m+1] = element(1., 0x1.3p-54);
    a[2*m+1] = element(-1.25, -0x1.7p-54);
    REAL c[] = {1., expansion(0.6, 0x1.1p-56), 1., expansion(1., -1e-25), 0.};
    REAL s[] = {-0., -0.8, 0., 0., 1.};
    for (const char *dir : {"F", "B"}) {
        auto gpu = mplapack_rotations::make_rows<REAL, SteqrElement>(m, n);
        Matrix b = a;
        gpu->upload(b.data());
        gpu->sweep(0, n, *dir == 'F', c, s);
        gpu->download(b.data());
        STEQR_LASR("R", "V", dir, m, n, c, s, a.data(), m);
        same(a, b, dir);
    }
    // Cross capacity, reverse on a partial packet, then download without
    // an explicit drain. The first signed-zero lane sees only identities.
    auto gpu = mplapack_rotations::make_rows<REAL, SteqrElement>(m, n, 16);
    Matrix b = a;
    gpu->upload(b.data());
    for (const char *dir : {"F", "B"}) for (int k = 0; k < 55; ++k) {
        INTEGER width = n - (k % 2);
        gpu->sweep(0, width, *dir == 'F', c, s);
        STEQR_LASR("R", "V", dir, m, width, c, s, a.data(), m);
    }
    gpu->download(b.data());
    same(a, b, "window");
}
void moving_windows() {
    constexpr INTEGER m = 65, n = 44;
    const INTEGER intervals[][2] = {{2,20}, {5,21}, {25,41}, {6,22}, {1,18}};
    Matrix cpu(m*n);
    for (INTEGER i = 0; i < m*n; ++i)
        cpu[i] = i % m ? element(1.+i%29, (i%17-8)*1e-23) : element(-0., -0.);
    Matrix gpu = cpu;
    auto rows = mplapack_rotations::make_rows<REAL, SteqrElement>(m, n, 16);
    rows->upload(gpu.data());
    Vec c(18), s(18);
    for (const char *dir : {"F", "B"}) {
        // One full window and nine pending sweeps at reversal and ROT.
        for (int k = 0; k < 25; ++k) {
            const auto &span = intervals[k%5];
            const INTEGER first = span[0], width = span[1]-first+1;
            for (INTEGER j = 0; j < width-1; ++j) {
                c[j] = (j+k)%5 ? expansion(.6, 0x1.1p-56) : REAL(1.);
                s[j] = (j+k)%5 ? ((j+k)%2 ? .8 : -.8) : -0.;
            }
            rows->sweep(first, width, *dir == 'F', c.data(), s.data());
            STEQR_LASR("R", "V", dir, m, width, c.data(), s.data(), cpu.data()+first*m, m);
        }
    }
    rows->adjacent(8, REAL(.8), REAL(.6));
#ifdef MPLAPACK_STEQR_COMPLEX
    CRrot(m, cpu.data()+8*m, 1, cpu.data()+9*m, 1, REAL(.8), REAL(.6));
#else
    Rrot(m, cpu.data()+8*m, 1, cpu.data()+9*m, 1, REAL(.8), REAL(.6));
#endif
    rows->download(gpu.data());
    same(cpu, gpu, "moving windows incl gaps");
}
struct Case {
    INTEGER n, ld, info = -42;
    Vec d, e;
    Matrix z;
    Vec work;
    Case(int k, bool split, double scale = 1.) : n(k), ld((k+2)|1), d(k), e(k - 1), z(ld*k, -77.), work(2*k, -88.) {
        for (int i = 0; i < k; ++i) {
            d[i] = (split ? expansion(2., (i%5)*1e-24) : expansion(k-i, 1e-24)) * scale;
            if (i < k - 1) e[i] = (split && (i == 1 || i%11 == 8)) ? REAL(0.) : expansion(0.125, -1e-23)*scale;
            for (int j = 0; j < k; ++j) z[i + j*ld] = element(1.+(i*7+j*17)%31, (i-j)*1e-26);
        }
    }
    bool entry(const char *mode = "V") {
        return STEQR_PUBLIC_ENTRY(mode,n,d.data(),e.data(),z.data(),ld,work.data(),info);
    }
    void dispatch() { STEQR_DRIVER("V",n,d.data(),e.data(),z.data(),ld,work.data(),info); }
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
    const char *key = STEQR_ENV "STEQR_CUDA_WAVE";
    for (const char *mode : {"0", "1", ""}) {
        if (*mode) setenv(key, mode, 1);
        else unsetenv(key);
        Case gpu = x;
        if (x.n == 1) { decline(gpu); gpu.dispatch(); }
        else require(gpu.entry(), "expected actual GPU solve");
        cpu.compare(gpu);
    }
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
    setenv(STEQR_ENV "CUDA","1",1);
    setenv(STEQR_ENV "LAPACK_CUDA","1",1);
    setenv(STEQR_ENV "CUDA_NGPUS","1",1);
    setenv(minimum,"2",1);
#ifndef QD_FMS
    {
        Case x(17,false), cpu = x;
        setenv(enable,"0",1);
        cpu.dispatch();
        require(cpu.info == 0, "no-FMS CPU convergence");
        setenv(enable,"1",1);
        decline(x);
        x.dispatch();
        cpu.compare(x);
        std::puts(STEQR_STRING(STEQR_PUBLIC_ENTRY) " no-FMS decline and fallback PASS");
        return 77;
    }
#endif
#if !defined(STEQR_TEST_MXCSR) || !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
    setenv(enable,"1",1);
    decline(Case(17,false));
    std::puts(STEQR_STRING(STEQR_PUBLIC_ENTRY) " unsupported host transactional decline PASS");
    return 0;
#endif
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || !count) return 77;
    directions();
    moving_windows();
    unsetenv(enable);
    unsetenv(minimum);
    decline(Case(63,false));
    Case automatic(64,false), reference = automatic;
    require(automatic.entry(), "automatic STEQR");
    setenv(enable,"0",1);
    reference.dispatch();
    reference.compare(automatic);
    setenv(minimum,"2",1);
    Case x(17,false), cpu = x;
    setenv(enable,"0",1);
    decline(x);
    cpu.dispatch();
    setenv(enable,"1",1);
    decline(x,"I"); decline(x,"N"); decline(x,"?");
    Case invalid = x;
    invalid.ld = 16;
    decline(invalid);
    setenv(STEQR_ENV "CUDA_NGPUS","2",1);
    decline(x);
    setenv(STEQR_ENV "CUDA_NGPUS","1",1);
    setenv(STEQR_ENV "LAPACK_CUDA","0",1);
    decline(x);
    setenv(STEQR_ENV "LAPACK_CUDA","1",1);
    Case nonfinite = x;
#ifdef MPLAPACK_STEQR_COMPLEX
    REAL &component = nonfinite.z[0].imag();
#else
    REAL &component = nonfinite.z[0];
#endif
    component.x[sizeof(component.x)/sizeof(double)-1] = std::numeric_limits<double>::infinity();
    decline(nonfinite);
    Case diagonal = x;
    diagonal.e.assign(diagonal.e.size(),0.);
    decline(diagonal);
    setenv(minimum,"18",1);
    decline(x);
    setenv(minimum,"17",1);
    Case before = x;
    require(!late_failure::failing_entry("V",x.n,x.d.data(),x.e.data(),x.z.data(),x.ld,x.work.data(),x.info), "late decline");
    require(late_failure::hits == 1, "late failure reached");
    before.compare(x);
    late_failure::STEQR_DRIVER("V",x.n,x.d.data(),x.e.data(),x.z.data(),x.ld,x.work.data(),x.info);
    require(late_failure::hits == 2, "dispatcher reached late failure");
    cpu.compare(x);
    setenv(minimum,"2",1);
    for (int n : {1,2,3,17,64,65,200,513}) {
        std::printf(STEQR_STRING(STEQR_PUBLIC_ENTRY) " n=%d\n", n);
        run(Case(n,false)); run(Case(n,true));
    }
#ifdef STEQR_TEST_MXCSR
    mxcsr_fallback();
#endif
    nonconvergence();
    run(Case(17,false,1e180)); run(Case(17,false,1e-180));
    std::puts(STEQR_STRING(STEQR_PUBLIC_ENTRY) " device PASS");
}
