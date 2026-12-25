--- a/mplapack/reference/Rhgeqz.cpp
+++ b/mplapack/reference/Rhgeqz.cpp
@@ -33,8 +33,11 @@
 //   Univ. of Colorado Denver
 //   NAG Ltd.
 
+#include <limits>
 #include <mpblas.h>
 #include <mplapack.h>
+#include <mplapack_arithmetic_params.h>
+#include <mplapack_arithmetic_params_double.h>
 
 void Rhgeqz(const char *job, const char *compq, const char *compz, INTEGER const n, INTEGER const ilo, INTEGER const ihi, REAL *h, INTEGER const ldh, REAL *t, INTEGER const ldt, REAL *alphar, REAL *alphai, REAL *beta, REAL *q, INTEGER const ldq, REAL *z, INTEGER const ldz, REAL *work, INTEGER const lwork, INTEGER &info) {
     bool ilschr = false;
@@ -63,8 +66,13 @@
     INTEGER ilastm = 0;
     INTEGER iiter = 0;
     REAL eshift = 0.0;
+    const INTEGER maxit_base = 30;
     INTEGER maxit = 0;
+    const INTEGER maxit_cap = 1000;
     INTEGER jiter = 0;
+    REAL eps = 0.0;
+    REAL eps_ref = 0.0;
+    REAL scale_ratio = 0.0;
     bool ilazro = false;
     bool ilazr2 = false;
     REAL temp = 0.0;
@@ -237,10 +245,12 @@
     //
     // Machine Constants
     //
-    in = ihi + 1 - ilo;
+    in = ihi - ilo + 1;
     safmin = Rlamch("S");
     safmax = one / safmin;
-    ulp = Rlamch("E") * Rlamch("B");
+    eps = Rlamch("E");
+    ulp = eps * Rlamch("B");
+    eps_ref = mplapack::get_arithmetic_params<double>().eps;
     anorm = Rlanhs("F", in, &h[(ilo - 1) + (ilo - 1) * ldh], ldh, work);
     bnorm = Rlanhs("F", in, &t[(ilo - 1) + (ilo - 1) * ldt], ldt, work);
     atol = max(safmin, ulp * anorm);
@@ -303,7 +313,17 @@
     }
     iiter = 0;
     eshift = zero;
-    maxit = 30 * (ihi - ilo + 1);
+    // The loop counts deflations too. Cap passes per active eigenvalue,
+    // scaling the double-precision budget with log(1/eps).
+    // Empty blocks skip this code. Leave room for the final jiter++
+    // and bound both the integer product and the conversion in iceil.
+    {
+        const INTEGER limit = std::numeric_limits<INTEGER>::max() / 2 + 1;
+        const INTEGER cap = in > limit / maxit_cap ? limit : maxit_cap * in;
+        scale_ratio = log(eps) / log(eps_ref);
+        const REAL budget = castREAL(maxit_base) * castREAL(in) * max(one, scale_ratio);
+        maxit = budget < castREAL(cap) ? iceil(budget) : cap;
+    }
     //
     for (jiter = 1; jiter <= maxit; jiter = jiter + 1) {
         //
@@ -520,11 +540,13 @@
             //
             // Exceptional shift.  Chosen for no particularly good reason.
             // (Single shift only.)
-            //
-            if ((castREAL(maxit) * safmin) * abs(h[(ilast - 1) + ((ilast - 1) - 1) * ldh]) < abs(t[((ilast - 1) - 1) + ((ilast - 1) - 1) * ldt])) {
+            // Preserve the old guard through pass 1000, then bound
+            // further additions to eshift using the full pass budget.
+            const INTEGER shift_guard = jiter <= maxit_cap ? min(maxit, maxit_cap) : maxit;
+            if ((castREAL(shift_guard) * safmin) * abs(h[(ilast - 1) + ((ilast - 1) - 1) * ldh]) < abs(t[((ilast - 1) - 1) + ((ilast - 1) - 1) * ldt])) {
                 eshift = h[(ilast - 1) + ((ilast - 1) - 1) * ldh] / t[((ilast - 1) - 1) + ((ilast - 1) - 1) * ldt];
             } else {
-                eshift += one / (safmin * castREAL(maxit));
+                eshift += one / (safmin * castREAL(shift_guard));
             }
             s1 = one;
             wr = eshift;
