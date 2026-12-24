#!/bin/sh
./sytrd_gpu_device_test_dd --quiet || exit $?
exec ./hetrd_gpu_device_test_dd --quiet
