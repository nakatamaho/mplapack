#include <mpblas_dd_cuda.h>
#define MPLAPACK_STEQR_CPU_DISPATCH
#include "../../../../mplapack/optimized/common/Rsteqr.cpp"
#undef MPLAPACK_STEQR_CPU_DISPATCH
#include "../../../../mplapack/optimized/common/Rsteqr_cuda_entry.cuh"

void Rsteqr(const char *compz, INTEGER n, REAL *d, REAL *e, REAL *z, INTEGER ldz, REAL *work, INTEGER &info) {
    if (!Rsteqr_dd_cuda(compz, n, d, e, z, ldz, work, info))
        steqr_cpu(compz, n, d, e, z, ldz, work, info);
}
