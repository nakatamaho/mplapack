// Inside the 512-bit translation unit only. Keep the original storage
// (including scratch) intact until the last worker has passed the range test.
namespace FRB_NS {
namespace {
#undef Rlamch
#include "bdsqr_iteration.h"

template<class T>
bool bidiagonal(const char *side, INTEGER n, INTEGER nv, INTEGER nu, INTEGER nc,
                mpfr_class *d, mpfr_class *e, T *v, INTEGER lv, T *u, INTEGER lu,
                T *c, INTEGER lc, mpfr_class *w, INTEGER &info)
{
    // Estimate unreduced blocks before copying matrices. At 512 bits tol is
    // about 2^-505. Discount small links against either adjacent diagonal
    // (more conservative than the initial global minimum-based threshold).
    // Also bound maxitr*n^2*safe_min (maxitr <= 1000).
    const auto floor_exp = std::max(mpfr_get_emin(), -mpfr_get_emax()) + 13 + 2*std::ilogb(double(n));
    auto linked = [&](INTEGER i) {
        auto x = e[i].get_mpfr_t();
        if (!mpfr_regular_p(x) || mpfr_get_exp(x) <= floor_exp) return false;
        auto small = [&](INTEGER j) {
            auto y = d[j].get_mpfr_t();
            return mpfr_regular_p(y) && mpfr_get_exp(x) + 504 <= mpfr_get_exp(y);
        };
        return !small(i) && !small(i+1);
    };
    // About m sweeps of m rotations per block; LASV2 needs no sweeps.
    double rotations = 0;
    for (INTEGER first = 0; first < n;) {
        INTEGER end = first + 1;
        while (end < n && linked(end-1)) ++end;
        const double m = end - first;
        if (m >= 3) rotations += m*m;
        first = end;
    }
    if (rotations < 0.5*n*n) return false;
    fcall cl(rotations*(double(nv)+nu+nc), 3);
    auto a = cl.vec(d,n,1,F_INOUT).p;
    auto b = cl.vec(e,n-1,1,F_INOUT).p;
    auto p = cl.vec(w,4*(n-1),1,F_INOUT).p;
    auto vt = nv ? cl.mat(v,n,nv,lv,rg_all(),F_INOUT).p : nullptr;
    auto left = nu ? cl.mat(u,nu,n,lu,rg_all(),F_INOUT).p : nullptr;
    auto rhs = nc ? cl.mat(c,n,nc,lc,rg_all(),F_INOUT).p : nullptr;
    INTEGER result = 0;
    if (!cl.run([&] {
        if constexpr (std::is_same_v<T,mpfr_class>)
            bd::Rbdsqr(side,n,nv,nu,nc,a,b,vt,n,left,std::max<INTEGER>(1,nu),rhs,n,p,result);
        else
            bd::Cbdsqr(side,n,nv,nu,nc,a,b,vt,n,left,std::max<INTEGER>(1,nu),rhs,n,p,result);
    })) return false;
    ++mplapack_bdsqr_done;
    info = result;
    return true;
}
}
#define BD_DRIVER(T) \
    bool bdsqr(const char *side, INTEGER n, INTEGER nv, INTEGER nu, INTEGER nc, \
               mpfr_class *d, mpfr_class *e, T *v, INTEGER lv, T *u, INTEGER lu, \
               T *c, INTEGER lc, mpfr_class *w, INTEGER &info) { \
        return bidiagonal(side,n,nv,nu,nc,d,e,v,lv,u,lu,c,lc,w,info); \
    }
BD_DRIVER(mpfr_class)
BD_DRIVER(mpc_class)
#undef BD_DRIVER
}
