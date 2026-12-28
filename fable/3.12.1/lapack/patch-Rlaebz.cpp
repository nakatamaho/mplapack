--- a/mplapack/reference/Rlaebz.cpp
+++ b/mplapack/reference/Rlaebz.cpp
@@ -35,6 +35,9 @@

 #include <mpblas.h>
 #include <mplapack.h>
+#if defined MPLAPACK_BUILD_WITH_GMP
+#include <limits>
+#endif

 void Rlaebz(INTEGER const ijob, INTEGER const nitmax, INTEGER const n, INTEGER const mmax, INTEGER const minp, INTEGER const nbmin, REAL const abstol, REAL const reltol, REAL const pivmin, REAL *d, REAL * /* e */, REAL *e2, INTEGER *nval, REAL *ab, REAL *c, INTEGER &mout, INTEGER *nab, REAL *work, INTEGER *iwork, INTEGER &info) {
     INTEGER ji = 0;
@@ -114,7 +117,14 @@ void Rlaebz(INTEGER const ijob, INTEGER const nitmax, INTEGER const n, INTEGER c
     //
     // Iteration loop
     //
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+    const INTEGER ordinary = 1024;
+    bool accelerate = false;
+    // Zero-based to avoid overflow even at the largest NITMAX.
+    for (jit = 0; jit < nitmax; jit = jit + 1) {
+#else
     for (jit = 1; jit <= nitmax; jit = jit + 1) {
+#endif
         //
         // Loop over intervals
         //
@@ -330,8 +340,84 @@ void Rlaebz(INTEGER const ijob, INTEGER const nitmax, INTEGER const n, INTEGER c
         //
         // Choose Midpoints
         //
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+        if (jit + 1 == ordinary && kf <= kl && nitmax > ordinary && pivmin > zero) {
+            // A 64-bit exponent in units of up to 64 bits (GMP limbs)
+            // needs at most 70 gap halvings. Reserve ten more trials for
+            // zero, rounding and the final factor-four interval, then a
+            // full mantissa. Below P even adjacent numbers may not meet
+            // RELTOL; keep the original search in that case too.
+            const INTEGER bits = castINTEGER(Rlamch("N"));
+            accelerate = nitmax - ordinary >= bits + 80 && reltol >= Rlamch("P");
+            INTEGER used = kl;
+            if (accelerate && ijob == 2) {
+                // A different midpoint may split a cluster before it converges.
+                // Splits partition a positive count into two positive counts;
+                // even empty or converged intervals occupy queue slots.
+                INTEGER free_slots = mmax;
+                for (INTEGER i = 0; i < kl; ++i) {
+                    const INTEGER lo = nab[i], hi = nab[i + mmax];
+                    // Check before subtracting even for signed extremes.
+                    if (hi < lo || (lo < 0 && hi > lo + free_slots)) {
+                        accelerate = false;
+                        break;
+                    }
+                    const INTEGER slots = hi == lo ? 1 : hi - lo;
+                    if (slots > free_slots) {
+                        accelerate = false;
+                        break;
+                    }
+                    free_slots -= slots;
+                }
+                used = mmax - free_slots;
+            }
+            // Endpoints and midpoints stored below working precision cannot
+            // resolve the tolerances this budget assumes.
+            for (INTEGER i = 0; accelerate && i < used; ++i) {
+#if defined MPLAPACK_BUILD_WITH_MPFR
+                accelerate = (INTEGER)mpfr_get_prec(ab[i].mpfr_data()) >= bits && (INTEGER)mpfr_get_prec(ab[i + mmax].mpfr_data()) >= bits && (INTEGER)mpfr_get_prec(c[i].mpfr_data()) >= bits;
+#else
+                accelerate = (INTEGER)mpf_get_prec(ab[i].mpf_data()) >= bits && (INTEGER)mpf_get_prec(ab[i + mmax].mpf_data()) >= bits && (INTEGER)mpf_get_prec(c[i].mpf_data()) >= bits;
+#endif
+            }
+        }
+#endif
         for (ji = kf; ji <= kl; ji = ji + 1) {
             c[ji - 1] = half * (ab[(ji - 1)] + ab[(ji - 1) + (2 - 1) * mmax]);
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+            // Keep the first 1024 ordinary trials. Then split at zero and
+            // halve wide exponent gaps, using PIVMIN as the magnitude
+            // floor. Separate roots avoid underflow of the product.
+            if (accelerate) {
+                const REAL &lo = ab[ji - 1], &hi = ab[ji - 1 + mmax];
+                if (lo < zero && hi > zero) {
+                    c[ji - 1] = zero;
+                } else {
+                    tmp1 = max(pivmin, min(abs(lo), abs(hi)));
+                    tmp2 = max(abs(lo), abs(hi));
+#if defined MPLAPACK_BUILD_WITH_GMP
+                    // mpf_sqrt rounds an odd limb exponent up before
+                    // halving it. Leave headroom for that and the product
+                    // at the raw limb limits (well beyond LONG_MAX bits).
+                    if (tmp2 <= tmp1 || tmp1.mpf_data()->_mp_exp <= std::numeric_limits<mp_exp_t>::min() + 2 ||
+                        tmp2.mpf_data()->_mp_exp >= std::numeric_limits<mp_exp_t>::max() - 2) {
+                        continue;
+                    }
+#endif
+                    if (tmp2 * half * half > tmp1) {
+                        REAL &mid = c[ji - 1];
+                        mid = sqrt(tmp1) * sqrt(tmp2);
+                        if (hi <= zero) {
+                            mid = -mid;
+                        }
+                        // Check after rounding to the caller's storage.
+                        if (!(lo < mid && mid < hi)) {
+                            mid = half * (lo + hi);
+                        }
+                    }
+                }
+            }
+#endif
         }
         //
         // If no more intervals to refine, quit.
