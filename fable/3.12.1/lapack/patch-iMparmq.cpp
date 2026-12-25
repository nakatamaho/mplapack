--- a/mplapack/reference/iMparmq.cpp
+++ b/mplapack/reference/iMparmq.cpp
@@ -35,6 +35,7 @@
 
 #include <mpblas.h>
 #include <mplapack.h>
+#include <string.h>
 
 INTEGER
 iMparmq(INTEGER const ispec, const char *name, const char * /* opts */, INTEGER const /* n */, INTEGER const ilo, INTEGER const ihi, INTEGER const /* lwork */) {
@@ -77,10 +78,6 @@
     const INTEGER inibl = 14;
     const INTEGER nibble = 14;
     const INTEGER knwswp = 500;
-    char subnam[6];
-    INTEGER ic = 0;
-    INTEGER iz = 0;
-    INTEGER i = 0;
     const INTEGER k22min = 14;
     const INTEGER kacmin = 14;
     const INTEGER icost = 17;
@@ -126,53 +123,11 @@
         // .     by making this choice dependent also upon the
         // .     NH=IHI-ILO+1.
         //
-        // Convert NAME to upper case if the first character is lower case.
-        //
-        return_value = 0;
-        subnam = *name;
-        ic = fem::ichar(subnam[0]);
-        iz = fem::ichar("Z");
-        if (iz == 90 || iz == 122) {
-            //
-            // ASCII character set
-            //
-            if (ic >= 97 && ic <= 122) {
-                subnam[0] = fem::fchar(ic - 32);
-                for (i = 2; i <= 6; i = i + 1) {
-                    ic = fem::ichar(subnam(i, i));
-                    if (ic >= 97 && ic <= 122) {
-                        subnam(i, i) = fem::fchar(ic - 32);
-                    }
-                }
-            }
-            //
-        } else if (iz == 233 || iz == 169) {
-            //
-            // EBCDIC character set
-            //
-            if ((ic >= 129 && ic <= 137) || (ic >= 145 && ic <= 153) || (ic >= 162 && ic <= 169)) {
-                subnam[0] = fem::fchar(ic + 64);
-                for (i = 2; i <= 6; i = i + 1) {
-                    ic = fem::ichar(subnam(i, i));
-                    if ((ic >= 129 && ic <= 137) || (ic >= 145 && ic <= 153) || (ic >= 162 && ic <= 169)) {
-                        subnam(i, i) = fem::fchar(ic + 64);
-                    }
-                }
-            }
-            //
-        } else if (iz == 218 || iz == 250) {
-            //
-            // Prime machines:  ASCII+128
-            //
-            if (ic >= 225 && ic <= 250) {
-                subnam[0] = fem::fchar(ic - 32);
-                for (i = 2; i <= 6; i = i + 1) {
-                    ic = fem::ichar(subnam(i, i));
-                    if (ic >= 225 && ic <= 250) {
-                        subnam(i, i) = fem::fchar(ic - 32);
-                    }
-                }
-            }
+        // MPLAPACK names such as Rlaqr0 already have an uppercase prefix.
+        char subnam[7] = {};
+        for (int i = 0; i < 6 && name[i] != '\0'; ++i) {
+            char c = name[i];
+            subnam[i] = (c >= 'a' && c <= 'z') ? c - 'a' + 'A' : c;
         }
         //
         if (strncmp(subnam + 1, "GGHRD", 5) == 0 || strncmp(subnam + 1, "GGHD3", 5) == 0) {
