#pragma once
#include "../../../../mplapack/optimized/common/bdsqr_cuda_config.h"
#include "steqr_transport.h"
#include "bdsqr_fixed.h"
inline bool bdsqr_fixed() {
    const char *s = std::getenv(BDSQR_ENV "_FIXED");
    return !s || !std::strcmp(s,"1");
}
#include "mpfr_pack_cuda.h"
#include <unistd.h>

__attribute__((visibility("hidden"))) bool bdsqr_plan(mplapackint);
namespace mplapack_rotations {
template<class S, class T>
std::unique_ptr<Resident<S,T>> make_rows(size_t, size_t, mplapack_mpfr_cuda::eigen_range, const char *);
}
namespace {
using EigenRange = mplapack_mpfr_cuda::eigen_range;
using F512 = mplapack_mpfr_cuda::Limb512;
unsigned bdsqr_capacity(size_t lanes) {
    const char *wave = std::getenv(BDSQR_ENV "_WAVE");
    const bool enabled = !wave || !std::strcmp(wave,"1");
    return enabled ? (lanes <= 704 ? 32 : 16) : 1;
}
// Charge all simultaneously live host buffers before allocating any of them.
// Reserve 64 bytes of allocator/header slack per 512-bit limb array.
bool bdsqr_fits(mplapack_eigen_cuda::Attempt &attempt, size_t n, size_t v, size_t r, size_t k) {
    size_t left = size_t(3) << 30; // allow three full complex operands at n=1024
    const long pages = sysconf(_SC_AVPHYS_PAGES), page = sysconf(_SC_PAGESIZE);
    if (pages > 0 && page > 0 && size_t(pages) <= SIZE_MAX / page)
        left = std::min(left, size_t(pages) * page / 2);
    if (const char *s = std::getenv(BDSQR_ENV "_HOST_BYTES")) {
        char *end;
        auto cap = std::strtoull(s, &end, 10);
        if (*s < '0' || *s > '9' || *end) return false;
        if (cap < left) left = cap;
    }
    const size_t budget = left;
    size_t device = 0;
    constexpr size_t parts = 1 + std::is_same_v<BdsqrElement, COMPLEX>;
    constexpr size_t element = sizeof(BdsqrElement) + parts * 128;
    // D/E/WORK and replay vector (at most n scales and n swaps plus growth).
    const size_t linear = 6 * (sizeof(REAL) + 128 + (bdsqr_fixed() ? 128 : 0)) + 256;
    if (n > left / linear) return false;
    left -= n * linear;
    auto charge = [&](size_t lanes, size_t copies) {
        if (!lanes) return true;
        const unsigned capacity = bdsqr_capacity(lanes);
        const size_t ring = (capacity == 1 ? 8 : 2*capacity) * sizeof(mplapack_mpfr_cuda::Rotation512);
        if (n > left / ring) return false;
        left -= n * ring;
        const size_t unit = copies * element + parts * sizeof(F512);
        if (lanes > left / unit / n) return false;
        left -= lanes * n * unit;
        device += lanes*n*parts*sizeof(F512) + n*capacity*sizeof(mplapack_mpfr_cuda::Rotation512) + sizeof(int);
        return true;
    };
    return charge(v,2) && charge(r,1) && charge(k,2) && attempt.reserve(budget-left,device);
}
void bdsqr_check(const REAL *a, size_t n, bool input = true, const EigenRange *range = nullptr) {
    for (size_t i = 0; i < n; ++i) {
        auto x = a[i].get_mpfr_t();
        if (mpfr_get_prec(x) != 512 || (input && !(range ? mplapack_mpfr_cuda_host::eigen_operand(x,*range) : mpfr_number_p(x))))
            throw std::domain_error("BDSQR MPFR operand");
    }
}
#ifdef MPLAPACK_BDSQR_COMPLEX
void bdsqr_check(const COMPLEX *a, size_t n, bool = true, const EigenRange *range = nullptr) {
    for (size_t i = 0; i < n; ++i) {
        auto z = a[i].mpc_data();
        for (auto x : {mpc_realref(z), mpc_imagref(z)})
            if (mpfr_get_prec(x) != 512 || !(range ? mplapack_mpfr_cuda_host::eigen_operand(x,*range) : mpfr_number_p(x)))
                throw std::domain_error("BDSQR MPC operand");
    }
}
#endif
#ifndef MPLAPACK_BDSQR_TEST_PROXY
void encode(F512 &out, mpfr_srcptr x) {
    if (!mplapack_mpfr_cuda_host::pack<512>(x, out, 1073741823L))
        throw std::range_error("BDSQR pack");
    out.sign = mpfr_signbit(x) ? -1 : 1;
}
void decode(mpfr_ptr x, const F512 &in) {
    if (in.is_zero()) mpfr_set_zero(x, in.sign);
    else mplapack_mpfr_cuda_host::unpack<512>(in, x);
}

struct BdsqrRows final : mplapack_rotations::Resident<REAL, BdsqrElement> {
    static constexpr bool both = std::is_same_v<BdsqrElement, COMPLEX>;
    const char *target;
    size_t cols, plane;
    std::vector<F512> data;
    std::unique_ptr<mplapack_mpfr_cuda::SteqrTransport> device;
    BdsqrRows(size_t m, size_t n, EigenRange range, const char *name) : target(name), cols(n), plane(m*n) {
        if (m > PTRDIFF_MAX / sizeof(F512) / (1+both) / n) throw std::length_error("BDSQR planes");
        data.resize(plane*(1+both));
        device = mplapack_mpfr_cuda::bdsqr_transport(m,n,both,range,bdsqr_capacity(m));
    }
    void upload(const BdsqrElement *a) override {
        for (size_t i=0; i<plane; ++i) {
#ifdef MPLAPACK_BDSQR_COMPLEX
            encode(data[i], mpc_realref(a[i].mpc_data()));
            encode(data[i+plane], mpc_imagref(a[i].mpc_data()));
#else
            encode(data[i], a[i].get_mpfr_t());
#endif
        }
        device->upload(data.data());
    }
    void submit(size_t first, size_t width, bool forward, const REAL *c, const REAL *s, bool rot) {
        if (width < 2 || width > cols || first > cols-width) throw std::out_of_range("BDSQR sweep");
        // ROT is unconditional (including identity) and stays a single launch.
        if (rot) device->flush();
        auto *p = device->acquire(first,width-1,forward);
        for (size_t j=0; j<width-1; ++j) {
            encode(p[j].c, c[j].get_mpfr_t());
            encode(p[j].s, s[j].get_mpfr_t());
            p[j].active = rot || c[j] != REAL(1.) || s[j] != REAL(0.);
        }
        device->apply(first,width-1,forward);
        if (rot) device->flush();
    }
    void sweep(size_t first, size_t width, bool forward, const REAL *c, const REAL *s) override {
        submit(first,width,forward,c,s,false);
    }
    void adjacent(size_t first, REAL c, REAL s) override { submit(first,2,true,&c,&s,true); }
    void drain() override {
        device->drain();
        const char *verbose = std::getenv(BDSQR_ENV "_VERBOSE");
        if (verbose && !std::strcmp(verbose,"1")) {
            const auto &s = device->stats;
            std::fprintf(stderr,"BDSQR target=%s rows=%zu batches=%zu waves=%zu waits=%zu wait=%.6f drain=%.6f\n",
                         target,plane/cols,s.batches,s.waves,s.waits,s.wait,s.drain);
        }
    }
    void download(BdsqrElement *a) override {
        device->download(data.data());
        for (size_t i=0; i<plane; ++i) {
#ifdef MPLAPACK_BDSQR_COMPLEX
            decode(mpc_realref(a[i].mpc_data()), data[i]);
            decode(mpc_imagref(a[i].mpc_data()), data[i+plane]);
#else
            decode(a[i].get_mpfr_t(), data[i]);
#endif
        }
    }
};
}
namespace mplapack_rotations {
template<> std::unique_ptr<Resident<REAL,BdsqrElement>> make_rows<REAL,BdsqrElement>(size_t m, size_t n, EigenRange range, const char *name) {
    return std::make_unique<BdsqrRows>(m,n,range,name);
}
}
#else
}
#endif
