#pragma once
#if defined(MPLAPACK_BUILD_WITH_DD)
#define QR_ENV "MPLAPACK_DD_"
#define QR_TYPE "dd"
#define QR_LIMBS 2
#define QR_BACKEND dd_backend
#elif defined(MPLAPACK_BUILD_WITH_TD)
#define QR_ENV "MPLAPACK_TD_"
#define QR_TYPE "td"
#define QR_LIMBS 3
#define QR_BACKEND td_backend
#elif defined(MPLAPACK_BUILD_WITH_QD)
#define QR_ENV "MPLAPACK_QD_"
#define QR_TYPE "qd"
#define QR_LIMBS 4
#define QR_BACKEND qd_backend
#else
#error Unsupported QR backend
#endif
// No QD headers required on the nvcc side. All pointers are private shadows.
namespace mplapack_qr {
inline namespace QR_BACKEND {
struct storage {
    void *device = nullptr;
    storage() = default;
    storage(const storage &) = delete;
    storage &operator=(const storage &) = delete;
    bool allocate(unsigned long bytes);
    ~storage();
};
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
bool resident(job &, storage &) __attribute__((visibility("hidden")));
}
}
