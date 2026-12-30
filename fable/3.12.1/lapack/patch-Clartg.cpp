--- a/mplapack/reference/Clartg.cpp
+++ b/mplapack/reference/Clartg.cpp
@@ -35,17 +35,31 @@
 
 #include <mpblas.h>
 #include <mplapack.h>
+#include <mplapack_lartg.h>
+
+inline REAL abssq(COMPLEX ff) {
+    REAL temp;
+    temp = (ff.real() * ff.real()) + (ff.imag() * ff.imag());
+    return temp;
+}
 
 void Clartg(COMPLEX const f, COMPLEX const g, REAL &c, COMPLEX &s, COMPLEX &r) {
     COMPLEX t = 0.0;
-    const REAL safmin = 1.0 + unhandled;
+#if defined(MPLAPACK_BUILD_WITH_MPFR) || defined(MPLAPACK_BUILD_WITH_GMP)
+    const auto &ap = mplapack::get_arithmetic_params<REAL>();
+    const REAL safmin = ap.safmin;
     REAL rtmin = sqrt(safmin);
+#else
+    const auto &ap = mplapack::detail::lartg_limits<REAL>();
+    const REAL &safmin = ap.safmin;
+    const REAL &rtmin = ap.rtmin;
+#endif
     //
     const COMPLEX czero = COMPLEX(0.0, 0.0);
     const REAL one = 1.0;
     const REAL zero = 0.0;
     REAL g1 = 0.0;
-    const REAL safmax = 1.0 + unhandled;
+    const REAL safmax = ap.safmax;
     REAL rtmax = 0.0;
     REAL g2 = 0.0;
     REAL d = 0.0;
@@ -71,7 +85,11 @@
             s = conj(g) / r;
         } else {
             g1 = max(abs(g.real()), abs(g.imag()));
+#if defined(MPLAPACK_BUILD_WITH_MPFR) || defined(MPLAPACK_BUILD_WITH_GMP)
             rtmax = sqrt(safmax / 2);
+#else
+            rtmax = ap.rtmax2;
+#endif
             if (g1 > rtmin && g1 < rtmax) {
                 //
                 // Use unscaled algorithm
@@ -99,8 +117,25 @@
     } else {
         f1 = max(abs(f.real()), abs(f.imag()));
         g1 = max(abs(g.real()), abs(g.imag()));
+#if defined(MPLAPACK_BUILD_WITH_MPFR) || defined(MPLAPACK_BUILD_WITH_GMP)
         rtmax = sqrt(safmax / 4);
+#else
+        rtmax = ap.rtmax4;
+#endif
-        if (f1 > rtmin && f1 < rtmax && g1 > rtmin && g1 < rtmax) {
+        REAL fsmall = min(abs(f.real()), abs(f.imag()));
+        REAL gsmall = min(abs(g.real()), abs(g.imag()));
+#if defined(MPLAPACK_BUILD_WITH_MPFR) || defined(MPLAPACK_BUILD_WITH_GMP)
+        REAL split_tol = sqrt(ap.eps);
+#else
+        const REAL &split_tol = ap.split_tol;
+#endif
+        bool use_unscaled = f1 > rtmin && f1 < rtmax && g1 > rtmin && g1 < rtmax;
+        if (use_unscaled && (f1 < one || g1 < one)) {
+            bool f_has_split = fsmall != zero && fsmall / f1 > split_tol;
+            bool g_has_split = gsmall != zero && gsmall / g1 > split_tol;
+            use_unscaled = !(f_has_split || g_has_split);
+        }
+        if (use_unscaled) {
             //
             // Use unscaled algorithm
             //
@@ -115,7 +150,7 @@
                 rtmax = rtmax * 2;
                 if (f2 > rtmin && h2 < rtmax) {
                     // safmin <= sqrt( f2*h2 ) <= safmax
-                    s = conj(g) * (f / sqrt(f2 * h2));
+                    s = (f / sqrt(f2)) * (conj(g) / sqrt(h2));
                 } else {
                     s = conj(g) * (r / h2);
                 }
@@ -171,7 +206,7 @@
                 rtmax = rtmax * 2;
                 if (f2 > rtmin && h2 < rtmax) {
                     // safmin <= sqrt( f2*h2 ) <= safmax
-                    s = conj(gs) * (fs / sqrt(f2 * h2));
+                    s = (fs / sqrt(f2)) * (conj(gs) / sqrt(h2));
                 } else {
                     s = conj(gs) * (r / h2);
                 }
