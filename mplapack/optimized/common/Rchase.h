// Ordered small Householder applications for the real QR chase.
// MPLAPACK_USE_RCHASE selects the hook at build time. MPLAPACK_BLAS_SIMD=0
// skips the kernel calls, not BLAS target-clone generation or resolution.
#pragma once
#include "../../../mpblas/optimized/common/Rgemm_qd_ops_common.h"
#include "../../../mpblas/optimized/common/Rgemm_simd_common.h"
#include <cstdlib>

namespace {
inline bool chase_enabled() {
    const char *s = std::getenv("MPLAPACK_BLAS_SIMD");
    return !s || !*s || std::strtol(s, nullptr, 10) != 0;
}

// Scalar word temporaries, as in Rblas_simd_common.h. Specialize this
// operation for each expansion width before enabling another backend.
struct ChaseDD {
    template <int Order>
    static MPLAPACK_GEMM_HD void apply(REAL *p, INTEGER d, const REAL &v2, const REAL &v3,
                                       const REAL &t1, const REAL &t2, const REAL &t3) {
        using mplapack_gemm::dd_bf_mul_w;
        using mplapack_gemm::dd_bf_add_w;
        double x0 = p[0].x[0], x1 = p[0].x[1];
        double y0 = p[d].x[0], y1 = p[d].x[1];
        double z0, z1, a, b, s, e;
        dd_bf_mul_w(v2.x[0], v2.x[1], y0, y1, a, b);
        dd_bf_add_w(x0, x1, a, b, s, e);
        if (Order == 3) {
            z0 = p[2*d].x[0];
            z1 = p[2*d].x[1];
            dd_bf_mul_w(v3.x[0], v3.x[1], z0, z1, a, b);
            dd_bf_add_w(s, e, a, b, s, e);
        }
        dd_bf_mul_w(s, e, t1.x[0], t1.x[1], a, b);
        dd_bf_add_w(x0, x1, -a, -b, p[0].x[0], p[0].x[1]);
        dd_bf_mul_w(s, e, t2.x[0], t2.x[1], a, b);
        dd_bf_add_w(y0, y1, -a, -b, p[d].x[0], p[d].x[1]);
        if (Order == 3) {
            dd_bf_mul_w(s, e, t3.x[0], t3.x[1], a, b);
            dd_bf_add_w(z0, z1, -a, -b, p[2*d].x[0], p[2*d].x[1]);
        }
    }
};

// Each lane owns one row (right) or column (left); no horizontal sums.
#define CHASE_KERNEL(name, order, left) \
    MPLAPACK_GEMM_CLONES static void name(INTEGER n, REAL *a, INTEGER ld, REAL v2, REAL t1, REAL t2, REAL v3 = 0., REAL t3 = 0.) { \
        MPLAPACK_GEMM_SIMD \
        for (INTEGER i = 0; i < n; ++i) \
            ChaseDD::apply<order>(a + (left ? i * ld : i), left ? 1 : ld, v2, v3, t1, t2, t3); \
    }
CHASE_KERNEL(right2, 2, false)
CHASE_KERNEL(left2, 2, true)
CHASE_KERNEL(right3, 3, false)
CHASE_KERNEL(left3, 3, true)
#undef CHASE_KERNEL
} // namespace
