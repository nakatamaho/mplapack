// Shared specialization of the generated scalar iteration. CUDA exports
// rotations to its resident targets; CPU keeps all operands in fcall.
namespace bd {
inline void check() {
    if (mplapack_freal_tls.bad->load(std::memory_order_relaxed)) throw std::range_error("BDSQR scalar");
}
inline mpfr_class host(const REAL &x) {
    check();
    mpfr_class a;
    fr_to_mpfr(a.get_mpfr_t(),x);
    return a;
}
inline REAL fixed(const mpfr_class &x) { return fr_from_mpfr<FRB_PB>(x.get_mpfr_t()); }
#undef Mxerbla
#define Rlamch FRB_NS::freal_rlamch
#define Mxerbla FRB_NS::freal_xerbla
#include "../../../../mplapack/reference/Rlas2.cpp"
#include "../../../../mplapack/reference/Rlasv2.cpp"

// Keep the two logs, their ratio, and the product passed to iceil in
// MPFR. castREAL is used only there and for sqrt(n). The tolerance power
// is also computed by MPFR; its clamp and multiplication by eps are exact.
struct Initial {
    mpfr_class value;
    friend REAL operator/(const Initial &a,const Initial &b) { return fixed(a.value / b.value); }
    friend mpfr_class operator*(const Initial &a,const REAL &b) { return a.value * host(b); }
    friend REAL sqrt(const Initial &a) { return sqrt(fixed(a.value)); }
};

#define Rlasq1(...) throw std::logic_error("BDSQR values only")
#define Rlartg(...) do { FRB_NS::Rlartg(__VA_ARGS__); check(); } while (0)
#undef castREAL
#define castREAL(x) Initial{castREAL_mpfr(x)}
#define log(x) Initial{log(host(x))}
#define pow(x,y) fixed(pow(host(x),host(y)))
#ifdef MPLAPACK_MPFR_BDSQR_EVENTS
#include "../cuda/bdsqr_adapter.h"
#else
#ifdef BDSQR_TEST_LIMIT
#define iceil(x) INTEGER(0)
#endif
#define Rrot Rrot_ns::Rrot_reference_cpu
#define CRrot CRrot_ns::CRrot_reference_cpu
#define Rscal Rscal_ns::Rscal_reference_cpu
#define CRscal CRscal_ns::CRscal_reference_cpu
#include "../../../../mplapack/reference/Rbdsqr.cpp"
#include "../../../../mplapack/reference/Cbdsqr.cpp"
#undef CRscal
#undef Rscal
#undef CRrot
#undef Rrot
#endif
#undef iceil
#undef pow
#undef log
#undef castREAL
#undef Rlartg
#undef Rlasq1
#undef BD_EVENT
#undef Mxerbla
#undef Rlamch
} // bd