#!/bin/sh
./sytrd_gpu_device_test_qd --quiet || exit $?
./hetrd_gpu_device_test_qd --quiet || exit $?
./gebrd_gpu_device_test_qd --quiet || exit $?
./cgebrd_gpu_device_test_qd --quiet || exit $?
export MPLAPACK_BLAS_SIMD=0
./cgebrd_gpu_device_test_qd || exit $?
exec ./cgebrd_gpu_device_test_qd --quiet
