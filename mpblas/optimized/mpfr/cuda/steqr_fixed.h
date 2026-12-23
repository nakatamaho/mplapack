#pragma once
#include <mpblas_mpfr_cuda.h>
namespace frb512 {
#define STEQR_FIXED(T) __attribute__((visibility("hidden"))) bool resident(const char *, mplapackint, mpfr_class *, mpfr_class *, T *, mplapackint, mpfr_class *, mplapackint &, bool)
STEQR_FIXED(mpfr_class);
STEQR_FIXED(mpc_class);
#undef STEQR_FIXED
}
