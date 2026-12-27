#pragma once
#include <mpc_cuda/cu_fcomplex.cuh>
namespace mpfr_trd {
using F = cu_fp::cu_freal<512>;
using Z = cu_fp::cu_fcomplex<512>;
template <class T> void mv(bool upper, int n, int ld, T *a, T *x, T *scaled, T *products, T *y, T one, int *bad);
template <class T> void rank2k(bool upper, int n, int k, int ld, T *a, T *b, T *c, T minus_one, int *bad);
} // namespace mpfr_trd
