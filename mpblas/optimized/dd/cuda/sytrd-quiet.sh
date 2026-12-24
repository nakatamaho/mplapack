#!/bin/sh
./sytrd_gpu_device_test_dd --quiet || exit $?
./hetrd_gpu_device_test_dd --quiet || exit $?
exec ./gebrd_gpu_device_test_dd --quiet
