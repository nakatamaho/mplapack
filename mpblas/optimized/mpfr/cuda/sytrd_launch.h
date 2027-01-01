#pragma once
#include <mpc_cuda/cu_fcomplex.cuh>
#include "Rgemm_kernel_cuda.h"
namespace mpfr_trd {
using F = cu_fp::cu_freal<512>;
using Z = cu_fp::cu_fcomplex<512>;
struct Status {
    int *bad;
    mplapack_mpfr_cuda::eigen_range range;
};
template <class T> void mv(bool upper, int n, int ld, T *a, T *x, T *scaled, T *products, T *y, T one, Status);
template <class T> void rank2k(bool upper, int n, int k, int ld, T *a, T *b, T *c, T minus_one, Status);
template <class T> void general_mv(bool trans, int m, int n, int ld, T *a, T *x, T *s, T *p, T *y, T one, Status);
template <class T> void general_update(bool trans, int m, int n, int k, T *a, T *b, T *c, int ld, T alpha, Status);
template<class T> void reflect(bool row, bool back, int m, int n, int k, T *v, T *t, T *c, int ld,
                               T *w, T *y, T one, T minus, Status);
} // namespace mpfr_trd
