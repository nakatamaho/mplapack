#pragma once
#include <functional>
#include <mpblas.h>

namespace frb512 {
// Matrix addresses belong to the entry's compact private shadows. Only
// scalar spans cross the precision boundary.
template<class T> struct BdsqrEvents {
    using I = mplapackint;
    std::function<void(const char *,const char *,const char *,I,I,mpfr_class *,mpfr_class *,T *,I)> sweep;
    std::function<void(I,T *,I,T *,I,mpfr_class,mpfr_class)> rot;
    std::function<void(I,mpfr_class,T *,I)> scale;
    std::function<void(I,T *,I,T *,I)> exchange;
    bool limited;
    // Like make_rows, only this entry point crosses the CUDA DSO boundary
    // for the instrumented proxies. The fixed arithmetic stays private.
    __attribute__((visibility("default"))) bool solve(const char *,I,I,I,I,mpfr_class *,mpfr_class *,T *,I,T *,I,T *,I,mpfr_class *,I &);
};
}
