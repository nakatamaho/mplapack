// Included once per driver. Keep the same workspace and crossover gates as
// the reference SYTRD hook, including when called through the direct ABI.
#include "org_bounds.h"
#include <mpblas.h>
#include <mplapack.h>
#include <mpblas_mpfr_cuda.h>
#include "../../../../mplapack/optimized/sytrd/dispatch.h"
#include <cstdint>
#include <cstdlib>
#include <cstring>
namespace mpfr_trd {
extern decltype(TRD_DRIVER) cpu;
}

bool TRD_DIRECT(const char *u, INTEGER n, TRD_VALUE *a, INTEGER ld, REAL *d, REAL *e, TRD_VALUE *tau, TRD_VALUE *work,
                INTEGER lw, INTEGER &info) {
    const char *mode = std::getenv(TRD_ENV "SYTRD_CUDA");
    if ((mode && std::strcmp(mode, "1")) || !u || n <= 32 || n > 32768 || ld < n || lw < n * 32 || !a || !d || !e ||
        !tau || !work)
        return false;
    const size_t matrix = mpfr_org::span(n, n, ld, sizeof(*a));
    if (!matrix)
        return false;
    // Conservative bounds include inter-column padding, not the gap after A.
    struct Region {
        const void *ptr;
        size_t bytes;
    };
    Region regions[] = {{a, matrix},
                        {d, n * sizeof(*d)},
                        {e, (n - 1) * sizeof(*e)},
                        {tau, (n - 1) * sizeof(*tau)},
                        {work, 32 * n * sizeof(*work)},
                        {&info, sizeof(info)}};
    for (const auto &r : regions) {
        auto p = reinterpret_cast<uintptr_t>(r.ptr);
        if (p > UINTPTR_MAX - r.bytes)
            return false;
        for (const auto &s : regions) {
            auto q = reinterpret_cast<uintptr_t>(s.ptr);
            if (&r != &s && p <= q && q - p < r.bytes)
                return false;
        }
    }
    bool upper = Mlsame(u, "U");
    if ((!upper && !Mlsame(u, "L")) || iMlaenv(1, TRD_NAME, u, n, -1, -1, -1) != 32 ||
        iMlaenv(3, TRD_NAME, u, n, -1, -1, -1) > 32)
        return false;
    for (INTEGER j = 0; j < n * 32; ++j) {
#ifdef TRD_COMPLEX
        auto z = work[j].mpc_data();
        if (mpfr_get_prec(mpc_realref(z)) != 512 || mpfr_get_prec(mpc_imagref(z)) != 512)
            return false;
#else
        if (mpfr_get_prec(work[j].get_mpfr_t()) != 512)
            return false;
#endif
    }
    if (!mpfr_trd::resident(upper, n, a, ld, d, e, tau))
        return false;
    info = 0;
    work[0] = n * 32;
    return true;
}
void TRD_DRIVER(const char *u, INTEGER n, TRD_VALUE *a, INTEGER ld, REAL *d, REAL *e, TRD_VALUE *tau, TRD_VALUE *work,
                INTEGER lw, INTEGER &info) {
    if (!TRD_DIRECT(u, n, a, ld, d, e, tau, work, lw, info))
        mpfr_trd::cpu(u, n, a, ld, d, e, tau, work, lw, info);
}
