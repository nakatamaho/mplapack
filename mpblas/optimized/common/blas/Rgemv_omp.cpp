/*
 * Copyright (c) 2026
 *      Nakata, Maho
 *      All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 * 1. Redistributions of source code must retain the above copyright
 *    notice, this list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright
 *    notice, this list of conditions and the following disclaimer in the
 *    documentation and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
 * OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 * HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
 * OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
 * SUCH DAMAGE.
 *
 */

// The reference Rgemv (mpblas/reference/Rgemv.cpp, unchanged) under the name
// Rgemv_reference_cpu, and Rgemv_omp: the same operations in parallel lanes.

#define Rgemv Rgemv_reference_cpu
#include "../../../reference/Rgemv.cpp"
#undef Rgemv
#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_FREAL_INSTANCE)
#include "../../mpfr/openmp/Rfreal_blas.h"
#endif

#include "../Rblas_cpu_common.h"

namespace {
bool ls(const char *a, const char *b) { return Mlsame(a, b) != 0; }
} // namespace

bool Rgemv_omp(const char *trans, INTEGER const m, INTEGER const n, REAL const alpha, REAL *a, INTEGER const lda, REAL *x, INTEGER const incx, REAL const beta, REAL *y, INTEGER const incy)
{
#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_FREAL_INSTANCE)
    // the fixed-precision kernels (../../mpfr/openmp/Rfreal_blas.h)
    if (Rgemv_freal(trans, m, n, alpha, a, lda, x, incx, beta, y, incy))
        return true;
#endif
    using namespace mplapack_blas;
    blas_call<REAL> c;
    if (!make_gemv<REAL>(c, ls, trans, m, n, alpha, a, lda, x, incx, beta, y, incy))
        return false;
#ifdef MPLAPACK_FREAL_INSTANCE
    // Split reference calls, not individual lanes: reuse alpha*x(j) across rows.
    if (const long grain = panel::grain()) {
        const long parts = c.s.trans ? n : m;
        return blas_split(c.work, parts, [&](long lo, long hi) {
            REAL *out = y + (incy > 0 ? lo : hi - parts) * incy;
            if (c.s.trans)
                Rgemv_reference_cpu(trans, m, hi - lo, alpha, a + lo * lda, lda, x, incx, beta, out, incy);
            else
                Rgemv_reference_cpu(trans, hi - lo, n, alpha, a + lo, lda, x, incx, beta, out, incy);
        }, grain);
    }
#endif
    return blas_cpu(c);
}
