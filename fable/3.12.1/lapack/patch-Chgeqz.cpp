--- a/mplapack/reference/Chgeqz.cpp
+++ b/mplapack/reference/Chgeqz.cpp
@@ -33,8 +33,11 @@
 //   Univ. of Colorado Denver
 //   NAG Ltd.
 
+#include <limits>
 #include <mpblas.h>
 #include <mplapack.h>
+#include <mplapack_arithmetic_params.h>
+#include <mplapack_arithmetic_params_double.h>
 
 void Chgeqz(const char *job, const char *compq, const char *compz, INTEGER const n, INTEGER const ilo, INTEGER const ihi, COMPLEX *h, INTEGER const ldh, COMPLEX *t, INTEGER const ldt, COMPLEX *alpha, COMPLEX *beta, COMPLEX *q, INTEGER const ldq, COMPLEX *z, INTEGER const ldz, COMPLEX *work, INTEGER const lwork, REAL *rwork, INTEGER &info) {
     COMPLEX x = 0.0;
@@ -65,8 +68,13 @@
     INTEGER ilastm = 0;
     INTEGER iiter = 0;
     COMPLEX eshift = 0.0;
+    const INTEGER maxit_base = 30;
     INTEGER maxit = 0;
+    const INTEGER maxit_cap = 1000;
     INTEGER jiter = 0;
+    REAL eps = 0.0;
+    REAL eps_ref = 0.0;
+    REAL scale_ratio = 0.0;
     bool ilazro = false;
     bool ilazr2 = false;
     INTEGER jch = 0;
@@ -189,9 +197,11 @@
     //
     // Machine Constants
     //
-    in = ihi + 1 - ilo;
+    in = ihi - ilo + 1;
     safmin = Rlamch("S");
-    ulp = Rlamch("E") * Rlamch("B");
+    eps = Rlamch("E");
+    ulp = eps * Rlamch("B");
+    eps_ref = mplapack::get_arithmetic_params<double>().eps;
     anorm = Clanhs("F", in, &h[(ilo - 1) + (ilo - 1) * ldh], ldh, rwork);
     bnorm = Clanhs("F", in, &t[(ilo - 1) + (ilo - 1) * ldt], ldt, rwork);
     atol = max(safmin, ulp * anorm);
@@ -253,7 +263,17 @@
     }
     iiter = 0;
     eshift = czero;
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
