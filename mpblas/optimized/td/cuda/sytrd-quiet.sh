#!/bin/sh
./sytrd_gpu_device_test_td --quiet || exit $?
./hetrd_gpu_device_test_td --quiet || exit $?
./gebrd_gpu_device_test_td --quiet || exit $?
./cgebrd_gpu_device_test_td --quiet || exit $?
export MPLAPACK_BLAS_SIMD=0
./cgebrd_gpu_device_test_td || exit $?
exec ./cgebrd_gpu_device_test_td --quiet
