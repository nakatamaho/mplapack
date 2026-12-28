--- a/mplapack/reference/Rstebz.cpp
+++ b/mplapack/reference/Rstebz.cpp
@@ -36,6 +36,16 @@
 #include <mpblas.h>
 #include <mplapack.h>

+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+// AB and C are scratch. Raise precision before writing any bounds.
+static void Rstebz_prepare(REAL *ab, INTEGER mmax) {
+    const INTEGER bits = castINTEGER(Rlamch("N"));
+    for (INTEGER i = 0; i < 3 * mmax; ++i) {
+        if ((INTEGER)ab[i].get_prec() < bits) ab[i].set_prec(bits);
+    }
+}
+#endif
+
 void Rstebz(const char *range, const char *order, INTEGER const n, REAL const vl, REAL const vu, INTEGER const il, INTEGER const iu, REAL const abstol, REAL *d, REAL *e, INTEGER &m, INTEGER &nsplit, REAL *w, INTEGER *iblock, INTEGER *isplit, REAL *work, INTEGER *iwork, INTEGER &info) {
     INTEGER irange = 0;
     INTEGER iorder = 0;
@@ -230,6 +240,13 @@
         // Compute Iteration parameters
         //
         itmax = castINTEGER((log(tnorm + pivmin) - log(pivmin)) / log(two)) + 2;
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+        // ITMAX is the exponent range here: up to 10^18 halvings. Rlaebz
+        // needs -log2(eps) steps for the mantissa and at most 1024 + 80 to
+        // find the exponent.
+        itmax = min(itmax, castINTEGER(Rlamch("N")) + 1104);
+        Rstebz_prepare(work + n, 2);
+#endif
         if (abstol <= zero) {
             atoli = ulp * tnorm;
         } else {
@@ -316,6 +333,19 @@
             //
             // Special Case -- IN=1
             //
+#if defined MPLAPACK_BUILD_WITH_GMP
+            if (irange == 1 || wl >= d[ibegin - 1]) {
+                nwl++;
+            }
+            if (irange == 1 || wu >= d[ibegin - 1]) {
+                nwu++;
+            }
+            if (irange == 1 || (wl < d[ibegin - 1] && wu >= d[ibegin - 1])) {
+                m++;
+                w[m - 1] = d[ibegin - 1];
+                iblock[m - 1] = jb;
+            }
+#else
             if (irange == 1 || wl >= d[ibegin - 1] - pivmin) {
                 nwl++;
             }
@@ -327,6 +357,7 @@
                 w[m - 1] = d[ibegin - 1];
                 iblock[m - 1] = jb;
             }
+#endif
         } else {
             //
             // General Case -- IN > 1
@@ -374,6 +405,9 @@
             //
             // Set Up Initial Interval
             //
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+            Rstebz_prepare(work + n, in);
+#endif
             work[(n + 1) - 1] = gl;
             work[(n + in + 1) - 1] = gu;
             Rlaebz(1, 0, in, in, 1, nb, atoli, rtoli, pivmin, &d[ibegin - 1], &e[ibegin - 1], &work[ibegin - 1], idumma, &work[(n + 1) - 1], &work[(n + 2 * in + 1) - 1], im, iwork, &w[(m + 1) - 1], &iblock[(m + 1) - 1], iinfo);
@@ -385,6 +419,12 @@
             // Compute Eigenvalues
             //
             itmax = castINTEGER((log(gu - gl + pivmin) - log(pivmin)) / log(two)) + 2;
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+            // ITMAX is the exponent range here: up to 10^18 halvings. Rlaebz
+            // needs -log2(eps) steps for the mantissa and at most 1024 + 80 to
+            // find the exponent.
+            itmax = min(itmax, castINTEGER(Rlamch("N")) + 1104);
+#endif
             Rlaebz(2, itmax, in, in, 1, nb, atoli, rtoli, pivmin, &d[ibegin - 1], &e[ibegin - 1], &work[ibegin - 1], idumma, &work[(n + 1) - 1], &work[(n + 2 * in + 1) - 1], iout, iwork, &w[(m + 1) - 1], &iblock[(m + 1) - 1], iinfo);
             //
             // Copy Eigenvalues Into W and IBLOCK
