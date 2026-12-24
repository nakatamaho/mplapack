#!/bin/sh
./sytrd_gpu_device_test_dd --quiet || exit $?
./hetrd_gpu_device_test_dd --quiet || exit $?
./gebrd_gpu_device_test_dd --quiet || exit $?
./cgebrd_gpu_device_test_dd --quiet || exit $?
export MPLAPACK_BLAS_SIMD=0
./cgebrd_gpu_device_test_dd || exit $?
exec ./cgebrd_gpu_device_test_dd --quiet
