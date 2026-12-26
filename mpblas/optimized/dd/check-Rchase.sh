#!/bin/sh
set -e
export OMP_NUM_THREADS=1
MPLAPACK_BLAS_SIMD=1 ./Rchase_test_dd
MPLAPACK_BLAS_SIMD=0 ./Rchase_test_dd
