#pragma once
#if defined(MPLAPACK_BUILD_WITH_DD)
#define TRD_NS dd_trd
#define TRD_ENV "MPLAPACK_DD_"
#define TRD_TYPE "dd"
#define TRD_LIMBS 2
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define TRD_NS td_trd
#define TRD_ENV "MPLAPACK_TD_"
#define TRD_TYPE "td"
#define TRD_LIMBS 3
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define TRD_NS qd_trd
#define TRD_ENV "MPLAPACK_QD_"
#define TRD_TYPE "qd"
#define TRD_LIMBS 4
#elif defined(MPLAPACK_BUILD_WITH_MPFR)
#define TRD_NS mpfr_trd
#define TRD_ENV "MPLAPACK_MPFR_"
#define TRD_TYPE "mpfr"
#endif
namespace TRD_NS {
struct times {
    double upload=0, download=0, exchange=0, symv=0, syr2k=0;
};
template<bool C> struct device;
template<bool C> bool fits(int n);
template<bool C> device<C> *create(int n, bool upper, bool verbose, times &t);
template<bool C> void upload(device<C> *, const void *matrix);
template<bool C> void destroy(device<C> *);
template<bool C> void download(device<C> *, int column, int count, void *panel);
template<bool C> void multiply(device<C> *, int size, const void *v, void *w);
template<bool C> void update(device<C> *, int size, const void *panel, const void *work);
}
