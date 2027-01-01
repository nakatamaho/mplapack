// Shadow only this precision. Keep the original CPU instantiation, then
// specialize the same reference body in its own arithmetic namespace.
#include "steqr_fixed.h"
#include "bdsqr_fixed.h"
#include <mplapack_arithmetic_params.h>
#include <mplapack_arithmetic_params_double.h>
#include "steqr_transport.h"
#include <cstdlib>
#include "mpfr_pack_cuda.h"
#include "../../../../mplapack/optimized/common/eigen_cuda_policy.h"
#include "../../../../mplapack/optimized/common/resident_rotations.h"
#include <chrono>
#include <cstdio>
#include <type_traits>
#include "mpfr_cuda_stack.h"
#include "sytrd_launch.h"
#define MPLAPACK_MPFR_BDSQR_EVENTS
#define MPLAPACK_MPFR_RESIDENT_BRD
#include "../openmp/Rfreal_blas_512.cpp"
#undef MPLAPACK_MPFR_RESIDENT_BRD

namespace frb512 {
__attribute__((visibility("hidden"))) void request_brd(bool enabled) { gebrd_ns::resident_requested=enabled; }
}

namespace frb512 {
#undef Rlamch
#undef Mxerbla
#define Rlamch FRB_NS::freal_rlamch
#define Mxerbla FRB_NS::freal_xerbla
#include "org_fixed.h"
namespace {
namespace real_z {
using SteqrElement = REAL;
#include "../../../../mplapack/optimized/common/resident_steqr.h"
}
namespace complex_z {
using SteqrElement = COMPLEX;
#define MPLAPACK_STEQR_COMPLEX
#include "../../../../mplapack/optimized/common/resident_steqr.h"
#undef MPLAPACK_STEQR_COMPLEX
}
#undef Rlamch
#undef Mxerbla

using F = mplapack_mpfr_cuda::Limb512;
// fcall has already checked precision, finiteness and exponent bounds.
// Copy the significand, never host pointers or object representations.
void pack_f(F &v, const REAL &x) {
    static_assert(sizeof(v.m) == sizeof(x.v.m), "512-bit significand");
    if (x.is_zero()) v.set_zero();
    else {
        v.exp = x.v.exp;
        std::memcpy(v.m, x.v.m, sizeof(v.m));
    }
    v.sign = x.v.sign;
}
void unpack_f(REAL &x, const F &v) {
    if (v.is_zero()) x.v.set_zero();
    else {
        x.v.exp = v.exp;
        std::memcpy(x.v.m, v.m, sizeof(v.m));
    }
    x.v.sign = v.sign;
    fr_check(x);
}

template<class T> struct Rows final : mplapack_rotations::Resident<REAL,T> {
    static constexpr bool both = std::is_same_v<T,COMPLEX>;
    size_t n;
    std::vector<F> packed;
    std::unique_ptr<mplapack_mpfr_cuda::SteqrTransport> device;
    Rows(size_t m, mplapack_mpfr_cuda::eigen_range range, unsigned capacity)
        : n(m), packed(n*n*(1+both)), device(mplapack_mpfr_cuda::steqr_transport(n,both,range,capacity)) {}
    void upload(const T *a) override {
        for (size_t i=0; i<n*n; ++i) {
            if constexpr (both) {
                pack_f(packed[i], a[i].re);
                pack_f(packed[i+n*n], a[i].im);
            } else pack_f(packed[i], a[i]);
        }
        device->upload(packed.data());
    }
    void sweep(size_t first, size_t width, bool forward, const REAL *c, const REAL *s) override {
        if (width < 2 || width > n || first > n-width) throw std::out_of_range("rotation sweep");
        auto *p = device->acquire(first,width-1,forward);
        for (size_t j=0; j<width-1; ++j) {
            pack_f(p[j].c, c[j]);
            pack_f(p[j].s, s[j]);
            p[j].active = c[j] != REAL(1.) || s[j] != REAL(0.);
        }
        device->apply(first,width-1,forward);
    }
    void drain() override { device->drain(); }
    void download(T *a) override {
        device->download(packed.data());
        for (size_t i=0; i<n*n; ++i) {
            if constexpr (both) {
                unpack_f(a[i].re, packed[i]);
                unpack_f(a[i].im, packed[i+n*n]);
            } else unpack_f(a[i], packed[i]);
        }
    }
};

template<class Context, class Z>
bool solve(const char *c, INTEGER n, mpfr_class *d, mpfr_class *e, Z *z, INTEGER ld,
           mpfr_class *w, INTEGER &info, bool verbose, const char *name) {
    using T = typename value_of<Z>::type;
    using Clock = std::chrono::steady_clock;
    using Seconds = std::chrono::duration<double>;
    const size_t m = n;
    if (m > PTRDIFF_MAX/m/sizeof(T) || m > PTRDIFF_MAX/m/sizeof(F)/2) return false;
    // Shadow + packed planes, scalar shadows, replay and pinned ring.
    constexpr size_t packed = sizeof(F) * (1 + std::is_same_v<Z,mpc_class>);
    constexpr size_t packet = sizeof(mplapack_mpfr_cuda::Rotation512);
    const char *wave = std::getenv("MPLAPACK_MPFR_STEQR_CUDA_WAVE");
    const unsigned capacity = (!wave || !std::strcmp(wave,"1"))
        ? (m <= 704 ? 32 : 16) : 1;
    // Two pinned batches (eight singles on legacy path), one device batch.
    // Descriptors are fixed-size host fields passed by value at launch.
    const size_t linear = 4*sizeof(REAL) + 128 + (capacity == 1 ? 8 : 2*capacity)*packet;
    if (m > (SIZE_MAX/m-linear)/(sizeof(T)+packed)) return false;
    mplapack_eigen_cuda::Attempt attempt;
    if (!attempt.reserve(m*(m*(sizeof(T)+packed)+linear), m*(m*packed+capacity*packet)+sizeof(int), verbose ? name : nullptr)) return false;
    const auto start = Clock::now();
    // Match the CPU driver's F_INOUT (including untouched WORK entries).
    // fcall owns all shadows, the sticky scalar error and the sole commit.
    fcall cl(double(n)*n*n, 3);
    // Mirror the CPU STEQR driver's eps^2 and literal guards.
    if (cl.emin < -1073741823L || cl.emax > 1073741823L || cl.emin > -1024 || cl.emax < 4) return false;
    auto *dp = cl.vec(d,n,1,F_INOUT).p;
    auto *ep = cl.vec(e,n-1,1,F_INOUT).p;
    auto *zp = cl.mat(z,n,n,ld,rg_all(),F_INOUT).p;
    auto *wp = cl.vec(w,2*(n-1),1,F_INOUT).p;
    INTEGER result = 0;
    size_t sweeps = 0, rotations = 0;
    Clock::time_point uploaded, applied, downloaded;
    mplapack_mpfr_cuda::SteqrStats stats;
    if (!cl.run([&] {
        std::lock_guard<std::mutex> lock(mplapack_mpfr_cuda_host::gpu_mutex());
        Rows<T> rows(m, {int(cl.emin), int(cl.emax)}, capacity);
        Context ctx{rows,zp,std::vector<unsigned char>(m-1),{}};
        rows.upload(zp);
        uploaded = Clock::now();
        ctx.solve(c,n,dp,ep,zp,n,wp,result);
        if (!ctx.sweeps || result < 0) throw std::runtime_error("no STEQR sweeps");
        rows.drain();
        applied = Clock::now();
        stats = rows.device->stats;
        rows.download(zp);
        downloaded = Clock::now();
        for (const auto &p : ctx.swaps)
            for (size_t i=0; i<m; ++i) std::swap(zp[p.first+i],zp[p.second+i]);
        sweeps = ctx.sweeps;
        rotations = ctx.rotations;
    })) return false;
    info = result;
    if (verbose) std::fprintf(stderr,"%s n=%zu sweeps=%zu rotations=%zu upload=%.6f apply=%.6f download=%.6f s k=%u batches=%zu waves=%zu waits=%zu wait=%.6f drain=%.6f host=%.6f\n",
        name,m,sweeps,rotations,Seconds(uploaded-start).count(),Seconds(applied-uploaded).count(),Seconds(downloaded-applied).count(),
        capacity,stats.batches,stats.waves,stats.waits,stats.wait,stats.drain,
        Seconds(applied-uploaded).count()-stats.wait-stats.drain);
    return true;
}
}
bool resident(const char *c, INTEGER n, mpfr_class *d, mpfr_class *e, mpfr_class *z,
              INTEGER ld, mpfr_class *w, INTEGER &info, bool verbose) {
    return solve<real_z::ResidentSteqr>(c,n,d,e,z,ld,w,info,verbose,"Rsteqr_mpfr_cuda");
}
bool resident(const char *c, INTEGER n, mpfr_class *d, mpfr_class *e, mpc_class *z,
              INTEGER ld, mpfr_class *w, INTEGER &info, bool verbose) {
    return solve<complex_z::ResidentSteqr>(c,n,d,e,z,ld,w,info,verbose,"Csteqr_mpfr_cuda");
}

namespace {
#include "../openmp/bdsqr_iteration.h"
#undef MPLAPACK_MPFR_BDSQR_EVENTS

// Keep the fcall lambda and its template instantiations local to this TU.
using I = mplapackint;
template<class T> bool solve_fixed(BdsqrEvents<T> &events,const char *side,I n,I nv,I nu,I nc,mpfr_class *d,mpfr_class *e,
                                   T *v,I lv,T *u,I lu,T *c,I lc,mpfr_class *w,I &info) {
    // pow(eps,-1/8) must fit before the reference clamp.
    static_assert(sizeof(REAL) <= 128, "BDSQR fixed scratch budget");
    if (mpfr_get_emax() < 65) return false;
    fcall cl(double(n)*n*n,3);
    auto a=cl.vec(d,n,1,F_INOUT).p, b=cl.vec(e,n-1,1,F_INOUT).p;
    auto p=cl.vec(w,4*(n-1),1,F_INOUT).p;
    return cl.run([&] {
        if constexpr (std::is_same_v<T,mpfr_class>) {
            bd::Real ctx{{events,v,u,c,p,w}};
            ctx.iterate(side,n,nv,nu,nc,a,b,nullptr,lv,nullptr,lu,nullptr,lc,p,info);
        } else {
            bd::Complex ctx{{events,v,u,c,p,w}};
            ctx.iterate(side,n,nv,nu,nc,a,b,v,lv,u,lu,c,lc,p,info);
        }
    });
}
}

template<class T> bool BdsqrEvents<T>::solve(const char *side,I n,I nv,I nu,I nc,mpfr_class *d,mpfr_class *e,
                                            T *v,I lv,T *u,I lu,T *c,I lc,mpfr_class *w,I &info) {
    return solve_fixed(*this,side,n,nv,nu,nc,d,e,v,lv,u,lu,c,lc,w,info);
}
template struct BdsqrEvents<mpfr_class>;
template struct BdsqrEvents<mpc_class>;
}
