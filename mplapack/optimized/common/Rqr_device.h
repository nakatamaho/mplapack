#pragma once
#if defined(MPLAPACK_BUILD_WITH_DD)
#define QR_ENV "MPLAPACK_DD_"
#define QR_TYPE "dd"
#define QR_LIMBS 2
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define QR_ENV "MPLAPACK_TD_"
#define QR_TYPE "td"
#define QR_LIMBS 3
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define QR_ENV "MPLAPACK_QD_"
#define QR_TYPE "qd"
#define QR_LIMBS 4
#else
#error Unsupported QR backend
#endif
// No QD headers required on the nvcc side. All pointers are private shadows.
namespace mplapack_qr {
struct phases {
    double panel = 0, triangular = 0, upload = 0, apply = 0, download = 0, tail = 0;
};
struct job {
    long m, n, b, split;
    bool form, verbose, complex;
    long simd_min;
    void *matrix, *t, *context;
    bool (*host)(job &, long, bool);
    phases times;
};
bool fits(long, long, long, bool) __attribute__((visibility("hidden")));
bool resident(job &) __attribute__((visibility("hidden")));
}
