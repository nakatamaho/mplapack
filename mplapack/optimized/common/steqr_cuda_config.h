#pragma once
#include <mpblas.h>
#include <mplapack.h>
#if defined(MPLAPACK_BUILD_WITH_DD)
#include <mpblas_dd_cuda.h>
#define STEQR_ENV "MPLAPACK_DD_"
#define STEQR_SYMBOL(fn) fn##_dd_cuda
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include <mpblas_td_cuda.h>
#define STEQR_ENV "MPLAPACK_TD_"
#define STEQR_SYMBOL(fn) fn##_td_cuda
#elif defined(MPLAPACK_BUILD_WITH_MPFR)
#include <mpblas_mpfr_cuda.h>
#define STEQR_ENV "MPLAPACK_MPFR_"
#define STEQR_SYMBOL(fn) fn##_mpfr_cuda
#elif defined(MPLAPACK_BUILD_WITH_QD)
#include <mpblas_qd_cuda.h>
#define STEQR_ENV "MPLAPACK_QD_"
#define STEQR_SYMBOL(fn) fn##_qd_cuda
#endif

#ifdef MPLAPACK_STEQR_COMPLEX
using SteqrElement = COMPLEX;
#define STEQR_DRIVER Csteqr
#define STEQR_LASR Clasr
#define STEQR_PUBLIC_ENTRY STEQR_SYMBOL(Csteqr)
#else
using SteqrElement = REAL;
#define STEQR_DRIVER Rsteqr
#define STEQR_LASR Rlasr
#define STEQR_PUBLIC_ENTRY STEQR_SYMBOL(Rsteqr)
#endif
#define STEQR_STRING_IMPL(x) #x
#define STEQR_STRING(x) STEQR_STRING_IMPL(x)
