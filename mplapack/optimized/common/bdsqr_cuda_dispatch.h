#include "bdsqr_cuda_config.h"
namespace {
#define Rbdsqr bdsqr_cpu
#include "../../reference/Rbdsqr.cpp"
#undef Rbdsqr
}
#include "Rbdsqr_cuda_entry.cuh"

void Rbdsqr(const char *uplo, INTEGER n, INTEGER ncvt, INTEGER nru, INTEGER ncc, REAL *d, REAL *e,
            REAL *vt, INTEGER ldvt, REAL *u, INTEGER ldu, REAL *c, INTEGER ldc, REAL *work, INTEGER &info) {
    if (!BDSQR_ENTRY(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, work, info))
        bdsqr_cpu(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, work, info);
}
