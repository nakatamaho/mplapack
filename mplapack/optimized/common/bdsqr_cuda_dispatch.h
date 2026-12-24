#include "bdsqr_cuda_config.h"
namespace {
#ifdef MPLAPACK_BDSQR_COMPLEX
#define Cbdsqr bdsqr_cpu
#include "../../reference/Cbdsqr.cpp"
#undef Cbdsqr
#else
#define Rbdsqr bdsqr_cpu
#include "../../reference/Rbdsqr.cpp"
#undef Rbdsqr
#endif
}
#include "Rbdsqr_cuda_entry.cuh"

void BDSQR_DRIVER(const char *uplo, INTEGER n, INTEGER ncvt, INTEGER nru, INTEGER ncc, REAL *d, REAL *e,
            BdsqrElement *vt, INTEGER ldvt, BdsqrElement *u, INTEGER ldu, BdsqrElement *c, INTEGER ldc, REAL *work, INTEGER &info) {
    if (!BDSQR_ENTRY(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, work, info))
        bdsqr_cpu(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, work, info);
}
