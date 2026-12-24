#!/bin/sh
./sytrd_gpu_device_test_td --quiet || exit $?
exec ./hetrd_gpu_device_test_td --quiet
