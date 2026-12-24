#!/bin/sh
./sytrd_gpu_device_test_qd --quiet || exit $?
exec ./hetrd_gpu_device_test_qd --quiet
