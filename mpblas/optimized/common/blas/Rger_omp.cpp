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

// The reference Rger (mpblas/reference/Rger.cpp, unchanged) under the name
// Rger_reference_cpu, and Rger_omp: the same operations in parallel lanes.

#define Rger Rger_reference_cpu
#include "../../../reference/Rger.cpp"
#undef Rger
#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_FREAL_INSTANCE)
#include "../../mpfr/openmp/Rfreal_blas.h"
#endif

#include "../Rblas_cpu_common.h"

namespace {
bool ls(const char *a, const char *b) { return Mlsame(a, b) != 0; }
} // namespace

bool Rger_omp(INTEGER const m, INTEGER const n, REAL const alpha, REAL *x, INTEGER const incx, REAL *y, INTEGER const incy, REAL *a, INTEGER const lda)
{
#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_FREAL_INSTANCE)
    // the fixed-precision kernels (../../mpfr/openmp/Rfreal_blas.h)
    if (Rger_freal(m, n, alpha, x, incx, y, incy, a, lda))
        return true;
#endif
    using namespace mplapack_blas;
    blas_call<REAL> c;
    if (!make_rank<REAL>(c, ls, 0, "U", m, n, alpha, x, incx, y, incy, a, lda))
        return false;
#ifdef MPLAPACK_FREAL_INSTANCE
    if (const long grain = panel::grain()) {
        return blas_split(c.work, n, [&](long lo, long hi) {
            REAL *ys = y + (incy > 0 ? lo : hi - n) * incy;
            Rger_reference_cpu(m, hi - lo, alpha, x, incx, ys, incy, a + lo * lda, lda);
        }, grain);
    }
#endif
    return blas_cpu(c);
}
