#pragma once
#if defined(MPLAPACK_BUILD_WITH_DD)
#define BRD_NS dd_brd
#define BRD_ENV "MPLAPACK_DD_"
#define BRD_TYPE "dd"
#define BRD_LIMBS 2
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define BRD_NS td_brd
#define BRD_ENV "MPLAPACK_TD_"
#define BRD_TYPE "td"
#define BRD_LIMBS 3
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define BRD_NS qd_brd
#define BRD_ENV "MPLAPACK_QD_"
#define BRD_TYPE "qd"
#define BRD_LIMBS 4
#endif
namespace BRD_NS {
template<bool C> struct device;
struct times {
    double gemv[2]{}, terms[2]{}, transfers=0, updates=0;
};
template<bool C> device<C> *create(int m,int n,bool profile,times &t);
template<bool C> void upload(device<C> *,const void *a);
template<bool C> void destroy(device<C> *);
template<bool C> void download(device<C> *,int offset,bool tail,void *a);
template<bool C> void multiply(device<C> *,bool trans,int rows,int cols,const void *x,int inc,void *y);
template<bool C> void update(device<C> *,int offset,const void *a,const void *xy);
}
