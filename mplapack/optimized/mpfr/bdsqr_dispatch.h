#include <mpblas.h>
#include <mplapack.h>
#include <cfenv>
#include <exception>
#include <limits>
#include <cstdint>

namespace {
// Packed strides are no larger. The last strided BLAS increment reaches
// 1 + cols*ld, even though that element is never accessed.
template<class I> constexpr bool index_fits(I ld, I cols) {
    return ld > 0 && cols >= 0 && cols <= (std::numeric_limits<I>::max()-1)/ld;
}
template<class I> constexpr bool index_boundary() {
    constexpr I m = std::numeric_limits<I>::max();
    return index_fits<I>(2,m/2) && !index_fits<I>(2,m/2+1) &&
           index_fits<I>(1,m-1) && !index_fits<I>(1,m);
}
static_assert(index_boundary<int32_t>() && index_boundary<int64_t>());
static_assert(!index_fits<int32_t>(65536,32769));

#ifdef BD_COMPLEX
using Element = COMPLEX;
#define Cbdsqr reference
#include "../../reference/Cbdsqr.cpp"
#undef Cbdsqr
#define BD_ENTRY Cbdsqr
#else
using Element = REAL;
#define Rbdsqr reference
#include "../../reference/Rbdsqr.cpp"
#undef Rbdsqr
#define BD_ENTRY Rbdsqr
#endif
}

bool mplapack_bdsqr_fixed_cpu();
namespace frb512 {
bool bdsqr(const char *, INTEGER, INTEGER, INTEGER, INTEGER, REAL *, REAL *,
           Element *, INTEGER, Element *, INTEGER, Element *, INTEGER, REAL *, INTEGER &);
}

void BD_ENTRY(const char *side, INTEGER n, INTEGER nv, INTEGER nu, INTEGER nc,
              REAL *d, REAL *e, Element *v, INTEGER lv, Element *u, INTEGER lu,
              Element *c, INTEGER lc, REAL *w, INTEGER &info)
{
    // Bound even the packed index products before constructing any shadows.
    auto fits = [](INTEGER ld, INTEGER cols) {
        return index_fits(ld,cols) && cols <= PTRDIFF_MAX / 256 / ld;
    };
    if (n >= 2 && (nv || nu || nc) && nu >= 0 && side && (Mlsame(side,"U") || Mlsame(side,"L")) &&
        (!nv || lv >= n) && lu >= nu && (!nc || lc >= n) &&
        fits(lv,nv) && fits(lu,n) && fits(lc,nc) && n <= std::numeric_limits<INTEGER>::max()/1000 &&
        mplapack_bdsqr_fixed_cpu() && !gmpfrxx_mkII::detail::build_options::enable_fma &&
        mpfrxx::default_rounding_mode() == MPFR_RNDN && std::fegetround() == FE_TONEAREST &&
        mpfr_get_emin() <= -512 && mpfr_get_emax() >= 65) {
        try {
            if (frb512::bdsqr(side,n,nv,nu,nc,d,e,v,lv,u,lu,c,lc,w,info)) return;
        } catch (const std::exception &) {
            // Allocation failure or sticky scalar error before fcall committed.
        }
    }
    reference(side,n,nv,nu,nc,d,e,v,lv,u,lu,c,lc,w,info);
}
