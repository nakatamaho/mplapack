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

/*
 * Parallel runs of a reference routine on independent parts of its output:
 * the columns of C in Cgemm, of B in Ctrmm/Ctrsm with side L, the rows with
 * side R, and so on.  Every element of the output is computed by the
 * reference code with the same operations in the same order as in one call,
 * so the result is the reference result bit for bit, for every type.
 *
 * blas_split(work, parts, run) calls run(p0, p1) on disjoint ranges covering
 * [0, parts) from OpenMP threads that carry the caller's MPFR/GMP precision
 * context (Rblas_cpu_common.h).  It returns false (the caller then makes one
 * reference call) when OpenMP is off (MPLAPACK_BLAS_OMP=0), there is one
 * thread, parts < 2 or work < MPLAPACK_BLAS_OMP_MIN (legacy policy).
 * A positive grain replaces that threshold: decline inside any parallel region
 * or below the full team's launch budget, then limit static chunks by
 * work/grain and independent outputs, never resizing the team.
 */

#ifndef _MPLAPACK_RBLAS_SPLIT_COMMON_H_
#define _MPLAPACK_RBLAS_SPLIT_COMMON_H_

#include <algorithm>
#include "Rblas_cpu_common.h"

namespace mplapack_blas {

// One means the caller should use its serial fallback. Only the positive
// grain policy excludes nested launches; preserve legacy nesting.
inline int blas_split_threads(double work, long parts, long grain, int available, bool nested)
{
    if (available < 2 || parts < 2 || blas_env_long("MPLAPACK_BLAS_OMP", 1) == 0)
        return 1;
    if (grain <= 0)
        return work < (double)blas_env_long("MPLAPACK_BLAS_OMP_MIN", 32768) ? 1 : available;
    // Warm libgomp launches cost about 1.5-1.8 us for 2-4 threads.
    // Budget two ~12 us grains through four, then conservatively scale
    // that launch floor linearly with the requested team (16 at 32).
    if (nested || work < grain * std::max(2.0, available / 2.0))
        return 1;
    return (int)std::min<double>(std::min<long>(parts, available), work / grain);
}

template <class F> bool blas_split(double work, long parts, F run, long grain = 0)
{
#ifndef _OPENMP
    (void)work, (void)parts, (void)run, (void)grain;
    return false;
#else
    // libgomp cannot reuse idle workers even inside an inactive parallel region.
    const int threads = blas_split_threads(work, parts, grain, omp_get_max_threads(), grain > 0 && omp_get_level() != 0);
    if (threads < 2)
        return false;
    const long chunks = grain > 0 ? threads : (threads > parts / 4 ? parts : 4L * threads);
    const long width = parts / chunks, extra = parts % chunks;
    const blas_thread_context ctx;
    auto chunk = [&](long q) {
        const blas_thread_context::scope sc(ctx);
        const long p0 = width * q + std::min(q, extra);
        run(p0, p0 + width + (q < extra));
    };
    if (grain > 0) {
#pragma omp parallel for schedule(static, 1)
        for (long q = 0; q < chunks; q++)
            chunk(q);
    } else {
#pragma omp parallel for schedule(dynamic, 1)
        for (long q = 0; q < chunks; q++)
            chunk(q);
    }
    return true;
#endif
}

} // namespace mplapack_blas

#endif
