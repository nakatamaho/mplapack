#include "steqr_cuda_config.h"
#define MPLAPACK_STEQR_CPU_DISPATCH
#ifdef MPLAPACK_STEQR_COMPLEX
#include "Csteqr.cpp"
#else
#include "Rsteqr.cpp"
#endif
#undef MPLAPACK_STEQR_CPU_DISPATCH
#ifndef MPLAPACK_BUILD_WITH_MPFR
#include "Rsteqr_cuda_entry.cuh"
#endif

void STEQR_DRIVER(const char *compz, INTEGER n, REAL *d, REAL *e, SteqrElement *z, INTEGER ldz, REAL *work, INTEGER &info) {
    if (!STEQR_ENTRY(compz, n, d, e, z, ldz, work, info))
        steqr_cpu(compz, n, d, e, z, ldz, work, info);
}
