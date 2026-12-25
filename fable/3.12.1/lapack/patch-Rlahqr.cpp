--- a/mplapack/reference/Rlahqr.cpp
+++ b/mplapack/reference/Rlahqr.cpp
@@ -37,5 +37,12 @@
 #include <mplapack.h>
 
+#ifdef MPLAPACK_USE_RCHASE
+#include "../optimized/common/Rchase.h"
+#endif
+
 void Rlahqr(bool const wantt, bool const wantz, INTEGER const n, INTEGER const ilo, INTEGER const ihi, REAL *h, INTEGER const ldh, REAL *wr, REAL *wi, INTEGER const iloz, INTEGER const ihiz, REAL *z, INTEGER const ldz, INTEGER &info) {
+#ifdef MPLAPACK_USE_RCHASE
+    const bool simd = chase_enabled();
+#endif
     const REAL zero = 0.0;
     INTEGER j = 0;
@@ -347,4 +354,9 @@
                 // in columns K to I2.
                 //
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && i2 >= k) {
+                    left3(i2 - (k) + 1, &h[(k - 1) + ((k) - 1) * ldh], ldh, v2, t1, t2, v3, t3);
+                } else
+#endif
                 for (j = k; j <= i2; j = j + 1) {
                     sum = h[(k - 1) + (j - 1) * ldh] + v2 * h[((k + 1) - 1) + (j - 1) * ldh] + v3 * h[((k + 2) - 1) + (j - 1) * ldh];
@@ -357,4 +369,9 @@
                 // matrix in rows I1 to min(K+3,I).
                 //
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && min(k + 3, i) >= i1) {
+                    right3(min(k + 3, i) - (i1) + 1, &h[((i1) - 1) + (k - 1) * ldh], ldh, v2, t1, t2, v3, t3);
+                } else
+#endif
                 for (j = i1; j <= min(k + 3, i); j = j + 1) {
                     sum = h[(j - 1) + (k - 1) * ldh] + v2 * h[(j - 1) + ((k + 1) - 1) * ldh] + v3 * h[(j - 1) + ((k + 2) - 1) * ldh];
@@ -368,4 +385,9 @@
                     // Accumulate transformations in the matrix Z
                     //
+#ifdef MPLAPACK_USE_RCHASE
+                    if (simd && ihiz >= iloz) {
+                        right3(ihiz - (iloz) + 1, &z[((iloz) - 1) + (k - 1) * ldz], ldz, v2, t1, t2, v3, t3);
+                    } else
+#endif
                     for (j = iloz; j <= ihiz; j = j + 1) {
                         sum = z[(j - 1) + (k - 1) * ldz] + v2 * z[(j - 1) + ((k + 1) - 1) * ldz] + v3 * z[(j - 1) + ((k + 2) - 1) * ldz];
@@ -380,4 +402,9 @@
                 // in columns K to I2.
                 //
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && i2 >= k) {
+                    left2(i2 - (k) + 1, &h[(k - 1) + ((k) - 1) * ldh], ldh, v2, t1, t2);
+                } else
+#endif
                 for (j = k; j <= i2; j = j + 1) {
                     sum = h[(k - 1) + (j - 1) * ldh] + v2 * h[((k + 1) - 1) + (j - 1) * ldh];
@@ -389,4 +416,9 @@
                 // matrix in rows I1 to min(K+3,I).
                 //
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && i >= i1) {
+                    right2(i - (i1) + 1, &h[((i1) - 1) + (k - 1) * ldh], ldh, v2, t1, t2);
+                } else
+#endif
                 for (j = i1; j <= i; j = j + 1) {
                     sum = h[(j - 1) + (k - 1) * ldh] + v2 * h[(j - 1) + ((k + 1) - 1) * ldh];
@@ -399,4 +431,9 @@
                     // Accumulate transformations in the matrix Z
                     //
+#ifdef MPLAPACK_USE_RCHASE
+                    if (simd && ihiz >= iloz) {
+                        right2(ihiz - (iloz) + 1, &z[((iloz) - 1) + (k - 1) * ldz], ldz, v2, t1, t2);
+                    } else
+#endif
                     for (j = iloz; j <= ihiz; j = j + 1) {
                         sum = z[(j - 1) + (k - 1) * ldz] + v2 * z[(j - 1) + ((k + 1) - 1) * ldz];
