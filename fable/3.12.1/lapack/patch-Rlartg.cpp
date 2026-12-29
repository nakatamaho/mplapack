--- a/mplapack/reference/Rlartg.cpp
+++ b/mplapack/reference/Rlartg.cpp
@@ -35,12 +35,22 @@
 
 #include <mpblas.h>
 #include <mplapack.h>
+#include <mplapack_lartg.h>
 
 void Rlartg(REAL const f, REAL const g, REAL &c, REAL &s, REAL &r) {
-    const REAL safmin = 1.0 + unhandled;
+#if defined(MPLAPACK_BUILD_WITH_MPFR) || defined(MPLAPACK_BUILD_WITH_GMP)
+    const auto &ap = mplapack::get_arithmetic_params<REAL>();
+    const REAL safmin = ap.safmin;
     REAL rtmin = sqrt(safmin);
-    const REAL safmax = 1.0 + unhandled;
+    const REAL safmax = ap.safmax;
     REAL rtmax = sqrt(safmax / 2);
+#else
+    const auto &limits = mplapack::detail::lartg_limits<REAL>();
+    const REAL &safmin = limits.safmin;
+    const REAL &safmax = limits.safmax;
+    const REAL &rtmin = limits.rtmin;
+    const REAL &rtmax = limits.rtmax2;
+#endif
     //
     REAL f1 = abs(f);
     REAL g1 = abs(g);
