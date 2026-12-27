#!/bin/sh
export OMP_NUM_THREADS=4
./sytrd_device_test_mpfr && ./gebrd_device_test_mpfr
