#!/bin/sh
./gebrd_device_test_mpfr --threshold || exit $?
exec ./gebrd_device_test_mpfr --quiet
