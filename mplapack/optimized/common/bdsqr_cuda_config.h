#pragma once
#include <mpblas.h>
#include <mplapack.h>
#include <mplapack_arithmetic_params.h>
#include <mplapack_arithmetic_params_double.h>
#if defined(MPLAPACK_BUILD_WITH_MPFR)
#include <mpblas_mpfr_cuda.h>
#define BDSQR_PREFIX "MPLAPACK_MPFR_"
#define BDSQR_SYMBOL(fn) fn##_mpfr_cuda
#elif defined(MPLAPACK_BUILD_WITH_DD)
#include <mpblas_dd_cuda.h>
#define BDSQR_PREFIX "MPLAPACK_DD_"
#define BDSQR_SYMBOL(fn) fn##_dd_cuda
#elif defined(MPLAPACK_BUILD_WITH_TD)
#include <mpblas_td_cuda.h>
#define BDSQR_PREFIX "MPLAPACK_TD_"
#define BDSQR_SYMBOL(fn) fn##_td_cuda
#elif defined(MPLAPACK_BUILD_WITH_QD)
#include <mpblas_qd_cuda.h>
#define BDSQR_PREFIX "MPLAPACK_QD_"
#define BDSQR_SYMBOL(fn) fn##_qd_cuda
#endif

#include "resident_rotations.h"
#include "eigen_cuda_policy.h"
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>
#if (defined(__i386__) || defined(__x86_64__)) && defined(__SSE__)
#include <xmmintrin.h>
#endif
#define BDSQR_ENV BDSQR_PREFIX "BDSQR_CUDA"
#ifdef MPLAPACK_BDSQR_COMPLEX
using BdsqrElement = COMPLEX;
#define BDSQR_DRIVER Cbdsqr
#define BDSQR_PUBLIC_ENTRY BDSQR_SYMBOL(Cbdsqr)
#else
using BdsqrElement = REAL;
#define BDSQR_DRIVER Rbdsqr
#define BDSQR_PUBLIC_ENTRY BDSQR_SYMBOL(Rbdsqr)
#endif
#define BDSQR_STRING_IMPL(x) #x
#define BDSQR_STRING(x) BDSQR_STRING_IMPL(x)
