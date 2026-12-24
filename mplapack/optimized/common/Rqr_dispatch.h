#pragma once
// Called only with a validated, blocked plan. Success commits A and (for
// GEQRF) tau. WORK and INFO remain exclusively owned by the driver.
bool mplapack_qr_resident(bool form, INTEGER m, INTEGER n, INTEGER k,
    REAL *a, INTEGER lda, REAL *tau, INTEGER b, INTEGER nx)
    __attribute__((visibility("hidden")));
bool mplapack_qr_resident(bool form, INTEGER m, INTEGER n, INTEGER k,
    COMPLEX *a, INTEGER lda, COMPLEX *tau, INTEGER b, INTEGER nx)
    __attribute__((visibility("hidden")));
