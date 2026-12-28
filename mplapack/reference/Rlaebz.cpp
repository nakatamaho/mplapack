/*
 * Copyright (c) 2008-2025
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

// Derived from LAPACK routine DLAEBZ.
// Original LAPACK authors:
//   Univ. of Tennessee
//   Univ. of California Berkeley
//   Univ. of Colorado Denver
//   NAG Ltd.

#include <mpblas.h>
#include <mplapack.h>
#if defined MPLAPACK_BUILD_WITH_GMP
#include <limits>
#endif

void Rlaebz(INTEGER const ijob, INTEGER const nitmax, INTEGER const n, INTEGER const mmax, INTEGER const minp, INTEGER const nbmin, REAL const abstol, REAL const reltol, REAL const pivmin, REAL *d, REAL * /* e */, REAL *e2, INTEGER *nval, REAL *ab, REAL *c, INTEGER &mout, INTEGER *nab, REAL *work, INTEGER *iwork, INTEGER &info) {
    INTEGER ji = 0;
    INTEGER jp = 0;
    REAL tmp1 = 0.0;
    const REAL zero = 0.0;
    INTEGER j = 0;
    INTEGER kf = 0;
    INTEGER kl = 0;
    const REAL two = 2.0;
    const REAL half = 1.0 / two;
    INTEGER jit = 0;
    INTEGER klnew = 0;
    REAL tmp2 = 0.0;
    INTEGER itmp1 = 0;
    INTEGER kfnew = 0;
    INTEGER itmp2 = 0;
    //
    // Check for Errors
    //
    info = 0;
    if (ijob < 1 || ijob > 3) {
        info = -1;
        return;
    }
    //
    // Initialize NAB
    //
    if (ijob == 1) {
        //
        // Compute the number of eigenvalues in the initial intervals.
        //
        mout = 0;
        for (ji = 1; ji <= minp; ji = ji + 1) {
            for (jp = 1; jp <= 2; jp = jp + 1) {
                tmp1 = d[1 - 1] - ab[(ji - 1) + (jp - 1) * mmax];
                if (abs(tmp1) < pivmin) {
                    tmp1 = -pivmin;
                }
                nab[(ji - 1) + (jp - 1) * mmax] = 0;
                if (tmp1 <= zero) {
                    nab[(ji - 1) + (jp - 1) * mmax] = 1;
                }
                //
                for (j = 2; j <= n; j = j + 1) {
                    tmp1 = d[j - 1] - e2[(j - 1) - 1] / tmp1 - ab[(ji - 1) + (jp - 1) * mmax];
                    if (abs(tmp1) < pivmin) {
                        tmp1 = -pivmin;
                    }
                    if (tmp1 <= zero) {
                        nab[(ji - 1) + (jp - 1) * mmax]++;
                    }
                }
            }
            mout += nab[(ji - 1) + (2 - 1) * mmax] - nab[(ji - 1)];
        }
        return;
    }
    //
    // Initialize for loop
    //
    // KF and KL have the following meaning:
    // Intervals 1,...,KF-1 have converged.
    // Intervals KF,...,KL  still need to be refined.
    //
    kf = 1;
    kl = minp;
    //
    // If IJOB=2, initialize C.
    // If IJOB=3, use the user-supplied starting point.
    //
    if (ijob == 2) {
        for (ji = 1; ji <= minp; ji = ji + 1) {
            c[ji - 1] = half * (ab[(ji - 1)] + ab[(ji - 1) + (2 - 1) * mmax]);
        }
    }
    //
    // Iteration loop
    //
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
    const INTEGER ordinary = 1024;
    bool accelerate = false;
    // Zero-based to avoid overflow even at the largest NITMAX.
    for (jit = 0; jit < nitmax; jit = jit + 1) {
#else
    for (jit = 1; jit <= nitmax; jit = jit + 1) {
#endif
        //
        // Loop over intervals
        //
        if (kl - kf + 1 >= nbmin && nbmin > 0) {
            //
            // Begin of Parallel Version of the loop
            //
            for (ji = kf; ji <= kl; ji = ji + 1) {
                //
                // Compute N(c), the number of eigenvalues less than c
                //
                work[ji - 1] = d[1 - 1] - c[ji - 1];
                iwork[ji - 1] = 0;
                if (work[ji - 1] <= pivmin) {
                    iwork[ji - 1] = 1;
                    work[ji - 1] = min(work[ji - 1], -pivmin);
                }
                //
                for (j = 2; j <= n; j = j + 1) {
                    work[ji - 1] = d[j - 1] - e2[(j - 1) - 1] / work[ji - 1] - c[ji - 1];
                    if (work[ji - 1] <= pivmin) {
                        iwork[ji - 1]++;
                        work[ji - 1] = min(work[ji - 1], -pivmin);
                    }
                }
            }
            //
            if (ijob <= 2) {
                //
                // IJOB=2: Choose all intervals containing eigenvalues.
                //
                klnew = kl;
                for (ji = kf; ji <= kl; ji = ji + 1) {
                    //
                    // Insure that N(w) is monotone
                    //
                    iwork[ji - 1] = min(nab[(ji - 1) + (2 - 1) * mmax], max(nab[(ji - 1)], iwork[ji - 1]));
                    //
                    // Update the Queue -- add intervals if both halves
                    // contain eigenvalues.
                    //
                    if (iwork[ji - 1] == nab[(ji - 1) + (2 - 1) * mmax]) {
                        //
                        // No eigenvalue in the upper interval:
                        // just use the lower interval.
                        //
                        ab[(ji - 1) + (2 - 1) * mmax] = c[ji - 1];
                        //
                    } else if (iwork[ji - 1] == nab[(ji - 1)]) {
                        //
                        // No eigenvalue in the lower interval:
                        // just use the upper interval.
                        //
                        ab[(ji - 1)] = c[ji - 1];
                    } else {
                        klnew++;
                        if (klnew <= mmax) {
                            //
                            // Eigenvalue in both intervals -- add upper to
                            // queue.
                            //
                            ab[(klnew - 1) + (2 - 1) * mmax] = ab[(ji - 1) + (2 - 1) * mmax];
                            nab[(klnew - 1) + (2 - 1) * mmax] = nab[(ji - 1) + (2 - 1) * mmax];
                            ab[(klnew - 1)] = c[ji - 1];
                            nab[(klnew - 1)] = iwork[ji - 1];
                            ab[(ji - 1) + (2 - 1) * mmax] = c[ji - 1];
                            nab[(ji - 1) + (2 - 1) * mmax] = iwork[ji - 1];
                        } else {
                            info = mmax + 1;
                        }
                    }
                }
                if (info != 0) {
                    return;
                }
                kl = klnew;
            } else {
                //
                // IJOB=3: Binary search.  Keep only the interval containing
                // w   s.t. N(w) = NVAL
                //
                for (ji = kf; ji <= kl; ji = ji + 1) {
                    if (iwork[ji - 1] <= nval[ji - 1]) {
                        ab[(ji - 1)] = c[ji - 1];
                        nab[(ji - 1)] = iwork[ji - 1];
                    }
                    if (iwork[ji - 1] >= nval[ji - 1]) {
                        ab[(ji - 1) + (2 - 1) * mmax] = c[ji - 1];
                        nab[(ji - 1) + (2 - 1) * mmax] = iwork[ji - 1];
                    }
                }
            }
            //
        } else {
            //
            // End of Parallel Version of the loop
            //
            // Begin of Serial Version of the loop
            //
            klnew = kl;
            for (ji = kf; ji <= kl; ji = ji + 1) {
                //
                // Compute N(w), the number of eigenvalues less than w
                //
                tmp1 = c[ji - 1];
                tmp2 = d[1 - 1] - tmp1;
                itmp1 = 0;
                if (tmp2 <= pivmin) {
                    itmp1 = 1;
                    tmp2 = min(tmp2, -pivmin);
                }
                //
                for (j = 2; j <= n; j = j + 1) {
                    tmp2 = d[j - 1] - e2[(j - 1) - 1] / tmp2 - tmp1;
                    if (tmp2 <= pivmin) {
                        itmp1++;
                        tmp2 = min(tmp2, -pivmin);
                    }
                }
                //
                if (ijob <= 2) {
                    //
                    // IJOB=2: Choose all intervals containing eigenvalues.
                    //
                    // Insure that N(w) is monotone
                    //
                    itmp1 = min(nab[(ji - 1) + (2 - 1) * mmax], max(nab[(ji - 1)], itmp1));
                    //
                    // Update the Queue -- add intervals if both halves
                    // contain eigenvalues.
                    //
                    if (itmp1 == nab[(ji - 1) + (2 - 1) * mmax]) {
                        //
                        // No eigenvalue in the upper interval:
                        // just use the lower interval.
                        //
                        ab[(ji - 1) + (2 - 1) * mmax] = tmp1;
                        //
                    } else if (itmp1 == nab[(ji - 1)]) {
                        //
                        // No eigenvalue in the lower interval:
                        // just use the upper interval.
                        //
                        ab[(ji - 1)] = tmp1;
                    } else if (klnew < mmax) {
                        //
                        // Eigenvalue in both intervals -- add upper to queue.
                        //
                        klnew++;
                        ab[(klnew - 1) + (2 - 1) * mmax] = ab[(ji - 1) + (2 - 1) * mmax];
                        nab[(klnew - 1) + (2 - 1) * mmax] = nab[(ji - 1) + (2 - 1) * mmax];
                        ab[(klnew - 1)] = tmp1;
                        nab[(klnew - 1)] = itmp1;
                        ab[(ji - 1) + (2 - 1) * mmax] = tmp1;
                        nab[(ji - 1) + (2 - 1) * mmax] = itmp1;
                    } else {
                        info = mmax + 1;
                        return;
                    }
                } else {
                    //
                    // IJOB=3: Binary search.  Keep only the interval
                    // containing  w  s.t. N(w) = NVAL
                    //
                    if (itmp1 <= nval[ji - 1]) {
                        ab[(ji - 1)] = tmp1;
                        nab[(ji - 1)] = itmp1;
                    }
                    if (itmp1 >= nval[ji - 1]) {
                        ab[(ji - 1) + (2 - 1) * mmax] = tmp1;
                        nab[(ji - 1) + (2 - 1) * mmax] = itmp1;
                    }
                }
            }
            kl = klnew;
            //
        }
        //
        // Check for convergence
        //
        kfnew = kf;
        for (ji = kf; ji <= kl; ji = ji + 1) {
            tmp1 = abs(ab[(ji - 1) + (2 - 1) * mmax] - ab[(ji - 1)]);
            tmp2 = max(abs(ab[(ji - 1) + (2 - 1) * mmax]), abs(ab[(ji - 1)]));
            if (tmp1 < max(abstol, pivmin, reltol * tmp2) || nab[(ji - 1)] >= nab[(ji - 1) + (2 - 1) * mmax]) {
                //
                // Converged -- Swap with position KFNEW,
                // then increment KFNEW
                //
                if (ji > kfnew) {
                    tmp1 = ab[(ji - 1)];
                    tmp2 = ab[(ji - 1) + (2 - 1) * mmax];
                    itmp1 = nab[(ji - 1)];
                    itmp2 = nab[(ji - 1) + (2 - 1) * mmax];
                    ab[(ji - 1)] = ab[(kfnew - 1)];
                    ab[(ji - 1) + (2 - 1) * mmax] = ab[(kfnew - 1) + (2 - 1) * mmax];
                    nab[(ji - 1)] = nab[(kfnew - 1)];
                    nab[(ji - 1) + (2 - 1) * mmax] = nab[(kfnew - 1) + (2 - 1) * mmax];
                    ab[(kfnew - 1)] = tmp1;
                    ab[(kfnew - 1) + (2 - 1) * mmax] = tmp2;
                    nab[(kfnew - 1)] = itmp1;
                    nab[(kfnew - 1) + (2 - 1) * mmax] = itmp2;
                    if (ijob == 3) {
                        itmp1 = nval[ji - 1];
                        nval[ji - 1] = nval[kfnew - 1];
                        nval[kfnew - 1] = itmp1;
                    }
                }
                kfnew++;
            }
        }
        kf = kfnew;
        //
        // Choose Midpoints
        //
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
        if (jit + 1 == ordinary && kf <= kl && nitmax > ordinary && pivmin > zero) {
            // A 64-bit exponent in units of up to 64 bits (GMP limbs)
            // needs at most 70 gap halvings. Reserve ten more trials for
            // zero, rounding and the final factor-four interval, then a
            // full mantissa. Below P even adjacent numbers may not meet
            // RELTOL; keep the original search in that case too.
            const INTEGER bits = castINTEGER(Rlamch("N"));
            accelerate = nitmax - ordinary >= bits + 80 && reltol >= Rlamch("P");
            INTEGER used = kl;
            if (accelerate && ijob == 2) {
                // A different midpoint may split a cluster before it converges.
                // Splits partition a positive count into two positive counts;
                // even empty or converged intervals occupy queue slots.
                INTEGER free_slots = mmax;
                for (INTEGER i = 0; i < kl; ++i) {
                    const INTEGER lo = nab[i], hi = nab[i + mmax];
                    // Check before subtracting even for signed extremes.
                    if (hi < lo || (lo < 0 && hi > lo + free_slots)) {
                        accelerate = false;
                        break;
                    }
                    const INTEGER slots = hi == lo ? 1 : hi - lo;
                    if (slots > free_slots) {
                        accelerate = false;
                        break;
                    }
                    free_slots -= slots;
                }
                used = mmax - free_slots;
            }
            // Endpoints and midpoints stored below working precision cannot
            // resolve the tolerances this budget assumes.
            for (INTEGER i = 0; accelerate && i < used; ++i) {
#if defined MPLAPACK_BUILD_WITH_MPFR
                accelerate = (INTEGER)mpfr_get_prec(ab[i].mpfr_data()) >= bits && (INTEGER)mpfr_get_prec(ab[i + mmax].mpfr_data()) >= bits && (INTEGER)mpfr_get_prec(c[i].mpfr_data()) >= bits;
#else
                accelerate = (INTEGER)mpf_get_prec(ab[i].mpf_data()) >= bits && (INTEGER)mpf_get_prec(ab[i + mmax].mpf_data()) >= bits && (INTEGER)mpf_get_prec(c[i].mpf_data()) >= bits;
#endif
            }
        }
#endif
        for (ji = kf; ji <= kl; ji = ji + 1) {
            c[ji - 1] = half * (ab[(ji - 1)] + ab[(ji - 1) + (2 - 1) * mmax]);
#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
            // Keep the first 1024 ordinary trials. Then split at zero and
            // halve wide exponent gaps, using PIVMIN as the magnitude
            // floor. Separate roots avoid underflow of the product.
            if (accelerate) {
                const REAL &lo = ab[ji - 1], &hi = ab[ji - 1 + mmax];
                if (lo < zero && hi > zero) {
                    c[ji - 1] = zero;
                } else {
                    tmp1 = max(pivmin, min(abs(lo), abs(hi)));
                    tmp2 = max(abs(lo), abs(hi));
#if defined MPLAPACK_BUILD_WITH_GMP
                    // mpf_sqrt rounds an odd limb exponent up before
                    // halving it. Leave headroom for that and the product
                    // at the raw limb limits (well beyond LONG_MAX bits).
                    if (tmp2 <= tmp1 || tmp1.mpf_data()->_mp_exp <= std::numeric_limits<mp_exp_t>::min() + 2 ||
                        tmp2.mpf_data()->_mp_exp >= std::numeric_limits<mp_exp_t>::max() - 2) {
                        continue;
                    }
#endif
                    if (tmp2 * half * half > tmp1) {
                        REAL &mid = c[ji - 1];
                        mid = sqrt(tmp1) * sqrt(tmp2);
                        if (hi <= zero) {
                            mid = -mid;
                        }
                        // Check after rounding to the caller's storage.
                        if (!(lo < mid && mid < hi)) {
                            mid = half * (lo + hi);
                        }
                    }
                }
            }
#endif
        }
        //
        // If no more intervals to refine, quit.
        //
        if (kf > kl) {
            goto statement_140;
        }
    }
//
// Converged
//
statement_140:
    info = max(kl + 1 - kf, (INTEGER)0);
    mout = kl;
    //
    // End of Rlaebz
    //
}
