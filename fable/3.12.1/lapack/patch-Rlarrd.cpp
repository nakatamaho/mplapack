--- a/mplapack/reference/Rlarrd.cpp
+++ b/mplapack/reference/Rlarrd.cpp
@@ -36,6 +36,16 @@
 #include <mpblas.h>
 #include <mplapack.h>

+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+// AB and C are scratch. Raise precision before writing any bounds.
+static void Rlarrd_prepare(REAL *ab, INTEGER mmax) {
+    const INTEGER bits = castINTEGER(Rlamch("N"));
+    for (INTEGER i = 0; i < 3 * mmax; ++i) {
+        if ((INTEGER)ab[i].get_prec() < bits) ab[i].set_prec(bits);
+    }
+}
+#endif
+
 void Rlarrd(const char *range, const char *order, INTEGER const n, REAL const vl, REAL const vu, INTEGER const il, INTEGER const iu, REAL *gers, REAL const reltol, REAL *d, REAL *e, REAL *e2, REAL const pivmin, INTEGER const nsplit, INTEGER *isplit, INTEGER &m, REAL *w, REAL *werr, REAL &wl, REAL &wu, INTEGER *iblock, INTEGER *indexw, REAL *work, INTEGER *iwork, INTEGER &info) {
     const INTEGER allrng = 1;
     INTEGER irange = 0;
@@ -195,6 +205,13 @@
         // IL through IU. The initial interval [GL,GU] from the global
         // Gerschgorin bounds GL and GU is refined by Rlaebz.
         itmax = castINTEGER((log(tnorm + pivmin) - log(pivmin)) / log(two)) + 2;
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+        // ITMAX is the exponent range here: up to 10^18 halvings. Rlaebz
+        // needs -log2(eps) steps for the mantissa and at most 1024 + 80 to
+        // find the exponent.
+        itmax = min(itmax, castINTEGER(Rlamch("N")) + 1104);
+        Rlarrd_prepare(work + n, 2);
+#endif
         work[(n + 1) - 1] = gl;
         work[(n + 2) - 1] = gl;
         work[(n + 3) - 1] = gu;
@@ -361,6 +378,9 @@
             }
             //
             // Find negcount of initial interval boundaries GL and GU
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+            Rlarrd_prepare(work + n, in);
+#endif
             work[(n + 1) - 1] = gl;
             work[(n + in + 1) - 1] = gu;
             Rlaebz(1, 0, in, in, 1, nb, atoli, rtoli, pivmin, &d[ibegin - 1], &e[ibegin - 1], &e2[ibegin - 1], idumma, &work[(n + 1) - 1], &work[(n + 2 * in + 1) - 1], im, iwork, &w[(m + 1) - 1], &iblock[(m + 1) - 1], iinfo);
@@ -375,6 +395,9 @@
             //
             // Compute Eigenvalues
             itmax = castINTEGER((log(gu - gl + pivmin) - log(pivmin)) / log(two)) + 2;
+#if defined MPLAPACK_BUILD_WITH_MPFR || defined MPLAPACK_BUILD_WITH_GMP
+            itmax = min(itmax, castINTEGER(Rlamch("N")) + 1104);
+#endif
             Rlaebz(2, itmax, in, in, 1, nb, atoli, rtoli, pivmin, &d[ibegin - 1], &e[ibegin - 1], &e2[ibegin - 1], idumma, &work[(n + 1) - 1], &work[(n + 2 * in + 1) - 1], iout, iwork, &w[(m + 1) - 1], &iblock[(m + 1) - 1], iinfo);
             if (iinfo != 0) {
                 info = iinfo;
