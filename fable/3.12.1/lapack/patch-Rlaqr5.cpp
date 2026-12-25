--- a/mplapack/reference/Rlaqr5.cpp
+++ b/mplapack/reference/Rlaqr5.cpp
@@ -37,5 +37,12 @@
 #include <mplapack.h>
 
+#ifdef MPLAPACK_USE_RCHASE
+#include "../optimized/common/Rchase.h"
+#endif
+
 void Rlaqr5(bool const wantt, bool const wantz, INTEGER const kacc22, INTEGER const n, INTEGER const ktop, INTEGER const kbot, INTEGER const nshfts, REAL *sr, REAL *si, REAL *h, INTEGER const ldh, INTEGER const iloz, INTEGER const ihiz, REAL *z, INTEGER const ldz, REAL *v, INTEGER const ldv, REAL *u, INTEGER const ldu, INTEGER const nv, REAL *wv, INTEGER const ldwv, INTEGER const nh, REAL *wh, INTEGER const ldwh) {
+#ifdef MPLAPACK_USE_RCHASE
+    const bool simd = chase_enabled();
+#endif
     //
     // ==== If there are no shifts, then there is nothing to do. ====
@@ -214,4 +221,9 @@
                 t1 = v[(m22 - 1) * ldv];
                 t2 = t1 * v[(2 - 1) + (m22 - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && min(kbot, k + 3) >= jtop) {
+                    right2(min(kbot, k + 3) - (jtop) + 1, &h[((jtop) - 1) + ((k + 1) - 1) * ldh], ldh, v[(2 - 1) + (m22 - 1) * ldv], t1, t2);
+                } else
+#endif
                 for (j = jtop; j <= min(kbot, k + 3); j = j + 1) {
                     refsum = h[(j - 1) + ((k + 1) - 1) * ldh] + v[(2 - 1) + (m22 - 1) * ldv] * h[(j - 1) + ((k + 2) - 1) * ldh];
@@ -232,4 +244,9 @@
                 t1 = v[(m22 - 1) * ldv];
                 t2 = t1 * v[(2 - 1) + (m22 - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && jbot >= k + 1) {
+                    left2(jbot - (k + 1) + 1, &h[((k + 1) - 1) + ((k + 1) - 1) * ldh], ldh, v[(2 - 1) + (m22 - 1) * ldv], t1, t2);
+                } else
+#endif
                 for (j = k + 1; j <= jbot; j = j + 1) {
                     refsum = h[((k + 1) - 1) + (j - 1) * ldh] + v[(2 - 1) + (m22 - 1) * ldv] * h[((k + 2) - 1) + (j - 1) * ldh];
@@ -291,4 +308,9 @@
                     t1 = v[(m22 - 1) * ldv];
                     t2 = t1 * v[(2 - 1) + (m22 - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                    if (simd && kdu >= max((INTEGER)1, ktop - incol)) {
+                        right2(kdu - (max((INTEGER)1, ktop - incol)) + 1, &u[((max((INTEGER)1, ktop - incol)) - 1) + ((kms + 1) - 1) * ldu], ldu, v[(2 - 1) + (m22 - 1) * ldv], t1, t2);
+                    } else
+#endif
                     for (j = max((INTEGER)1, ktop - incol); j <= kdu; j = j + 1) {
                         refsum = u[(j - 1) + ((kms + 1) - 1) * ldu] + v[(2 - 1) + (m22 - 1) * ldv] * u[(j - 1) + ((kms + 2) - 1) * ldu];
@@ -299,4 +321,9 @@
                     t1 = v[(m22 - 1) * ldv];
                     t2 = t1 * v[(2 - 1) + (m22 - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                    if (simd && ihiz >= iloz) {
+                        right2(ihiz - (iloz) + 1, &z[((iloz) - 1) + ((k + 1) - 1) * ldz], ldz, v[(2 - 1) + (m22 - 1) * ldv], t1, t2);
+                    } else
+#endif
                     for (j = iloz; j <= ihiz; j = j + 1) {
                         refsum = z[(j - 1) + ((k + 1) - 1) * ldz] + v[(2 - 1) + (m22 - 1) * ldv] * z[(j - 1) + ((k + 2) - 1) * ldz];
@@ -400,4 +427,9 @@
                 t2 = t1 * v[(2 - 1) + (m - 1) * ldv];
                 t3 = t1 * v[(3 - 1) + (m - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && min(kbot, k + 3) >= jtop) {
+                    right3(min(kbot, k + 3) - (jtop) + 1, &h[((jtop) - 1) + ((k + 1) - 1) * ldh], ldh, v[(2 - 1) + (m - 1) * ldv], t1, t2, v[(3 - 1) + (m - 1) * ldv], t3);
+                } else
+#endif
                 for (j = jtop; j <= min(kbot, k + 3); j = j + 1) {
                     refsum = h[(j - 1) + ((k + 1) - 1) * ldh] + v[(2 - 1) + (m - 1) * ldv] * h[(j - 1) + ((k + 2) - 1) * ldh] + v[(3 - 1) + (m - 1) * ldv] * h[(j - 1) + ((k + 3) - 1) * ldh];
@@ -479,4 +511,9 @@
                 t2 = t1 * v[(2 - 1) + (m - 1) * ldv];
                 t3 = t1 * v[(3 - 1) + (m - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                if (simd && jbot >= max(ktop, krcol + 2 * m)) {
+                    left3(jbot - (max(ktop, krcol + 2 * m)) + 1, &h[((k + 1) - 1) + ((max(ktop, krcol + 2 * m)) - 1) * ldh], ldh, v[(2 - 1) + (m - 1) * ldv], t1, t2, v[(3 - 1) + (m - 1) * ldv], t3);
+                } else
+#endif
                 for (j = max(ktop, krcol + 2 * m); j <= jbot; j = j + 1) {
                     refsum = h[((k + 1) - 1) + (j - 1) * ldh] + v[(2 - 1) + (m - 1) * ldv] * h[((k + 2) - 1) + (j - 1) * ldh] + v[(3 - 1) + (m - 1) * ldv] * h[((k + 3) - 1) + (j - 1) * ldh];
@@ -504,4 +541,9 @@
                     t2 = t1 * v[(2 - 1) + (m - 1) * ldv];
                     t3 = t1 * v[(3 - 1) + (m - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                    if (simd && i4 >= i2) {
+                        right3(i4 - (i2) + 1, &u[((i2) - 1) + ((kms + 1) - 1) * ldu], ldu, v[(2 - 1) + (m - 1) * ldv], t1, t2, v[(3 - 1) + (m - 1) * ldv], t3);
+                    } else
+#endif
                     for (j = i2; j <= i4; j = j + 1) {
                         refsum = u[(j - 1) + ((kms + 1) - 1) * ldu] + v[(2 - 1) + (m - 1) * ldv] * u[(j - 1) + ((kms + 2) - 1) * ldu] + v[(3 - 1) + (m - 1) * ldv] * u[(j - 1) + ((kms + 3) - 1) * ldu];
@@ -522,4 +564,9 @@
                     t2 = t1 * v[(2 - 1) + (m - 1) * ldv];
                     t3 = t1 * v[(3 - 1) + (m - 1) * ldv];
+#ifdef MPLAPACK_USE_RCHASE
+                    if (simd && ihiz >= iloz) {
+                        right3(ihiz - (iloz) + 1, &z[((iloz) - 1) + ((k + 1) - 1) * ldz], ldz, v[(2 - 1) + (m - 1) * ldv], t1, t2, v[(3 - 1) + (m - 1) * ldv], t3);
+                    } else
+#endif
                     for (j = iloz; j <= ihiz; j = j + 1) {
                         refsum = z[(j - 1) + ((k + 1) - 1) * ldz] + v[(2 - 1) + (m - 1) * ldv] * z[(j - 1) + ((k + 2) - 1) * ldz] + v[(3 - 1) + (m - 1) * ldv] * z[(j - 1) + ((k + 3) - 1) * ldz];
