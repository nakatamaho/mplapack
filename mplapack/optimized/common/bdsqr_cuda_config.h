#pragma once
#include <mpblas.h>
#include <mplapack.h>
#include <mplapack_arithmetic_params.h>
#include <mplapack_arithmetic_params_double.h>
#include <mpblas_dd_cuda.h>
#include "resident_rotations.h"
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
#define BDSQR_ENV "MPLAPACK_DD_BDSQR_CUDA"
