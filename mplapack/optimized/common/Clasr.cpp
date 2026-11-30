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

// Clasr of the optimized libraries: try MPFR freal first, then use the
// reference code on independent column ranges (side L) or row ranges (side R).
// Each element sees the same rotation order as in one reference call.

#include <mpblas.h>
#include <mplapack.h>
#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_FREAL_INSTANCE)
#include "../../../mpblas/optimized/mpfr/openmp/Rfreal_blas.h"
#endif

#define Clasr Clasr_reference_cpu
#include "../../reference/Clasr.cpp"
#undef Clasr

#include "../../../mpblas/optimized/common/Rblas_split_common.h"

void Clasr(const char *side, const char *pivot, const char *direct, INTEGER const m, INTEGER const n, REAL *c, REAL *s, COMPLEX *a, INTEGER const lda) {
#if defined(MPLAPACK_BUILD_WITH_MPFR) && !defined(MPLAPACK_FREAL_INSTANCE)
    if (Clasr_freal(side, pivot, direct, m, n, c, s, a, lda))
        return;
#endif
#ifdef _OPENMP
    if (!omp_in_parallel()) {
        const bool left = Mlsame(side, "L");
        if ((left || Mlsame(side, "R")) && (Mlsame(pivot, "V") || Mlsame(pivot, "T") || Mlsame(pivot, "B")) &&
            (Mlsame(direct, "F") || Mlsame(direct, "B")) && m > 0 && n > 0 && lda >= m) {
            const INTEGER parts = left ? n : m;
            const INTEGER rotations = (left ? m : n) - 1;
            if (mplapack_blas::blas_split(4.0 * rotations * parts, parts, [&](long p0, long p1) {
                    if (left)
                        Clasr_reference_cpu(side, pivot, direct, m, p1 - p0, c, s, a + p0 * lda, lda);
                    else
                        Clasr_reference_cpu(side, pivot, direct, p1 - p0, n, c, s, a + p0, lda);
                }))
                return;
        }
    }
#endif
    Clasr_reference_cpu(side, pivot, direct, m, n, c, s, a, lda);
}
