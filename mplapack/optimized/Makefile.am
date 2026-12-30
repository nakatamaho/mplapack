SUBDIRS = gmp mpfr qd dd td double binary80 binary128

check_PROGRAMS = eigen_cuda_policy_test
TESTS = $(check_PROGRAMS)
eigen_cuda_policy_test_LDFLAGS = $(AM_LDFLAGS) -pthread
eigen_cuda_policy_test_SOURCES = common/test/eigen_cuda_policy_test.cpp

EXTRA_DIST = README.md common/README.md common/Rlookahead_common.h common/Rpotrf_common.h common/Rgetrf_common.h \
common/Rinverse_cpu_common.h common/Rinverse_cpu_blas.h common/test/Rinverse_test.h \
common/Rinverse_gpu_common.cuh common/Rinverse_schedule.h common/Rinverse_cuda_entry.cuh common/Rinverse_dispatch.h common/Rinverse_cuda.md \
common/test/Rinverse_gpu_test.cpp common/test/Rinverse_gpu_device_test.cu \
common/inverse_dev/inverse_dev.h common/inverse_dev/Rdot_dev.h common/inverse_dev/Cdotc_dev.h \
common/inverse_dev/Rscal_dev.h common/inverse_dev/Rtrmv_dev.h common/inverse_dev/Ctrmv_dev.h \
common/inverse_dev/Rgemv_dev.h common/inverse_dev/Rtrmm_dev.h common/inverse_dev/Rtrsm_dev.h \
common/inverse_dev/Rgemm_dev.h common/inverse_dev/Rsyrk_dev.h common/inverse_dev/Clacgv_dev.h \
common/inverse_dev/Rtrti2_dev.h common/inverse_dev/Ctrti2_dev.h \
common/inverse_dev/Rlauu2_dev.h common/inverse_dev/Clauu2_dev.h \
common/Rpotrf_gpu_common.cuh common/Rpotrf_small_common.cuh common/Rpotrf_right_common.cuh common/Rpotrf_cuda_entry.cuh \
common/Rgetrf_gpu_common.cuh common/Rgetrf_cuda_entry.cuh common/Rgetrf_multi_gpu.cuh common/Rpotrf_multi_gpu.cuh \
common/Rsolver_cuda_entry.cuh common/Rsolver_entries.h common/Rsolver_cpu_fallback.h common/Rsolver_cpu_factor_fallback.h common/Rfactor_cpu_blas.h common/Rsolver_cuda.md \
common/test/Rsolver_gpu_test.cpp common/test/Rsolver_gpu_device_test.cu \
common/test/Rsolver_copy_delay.cpp common/test/Rsolver_constant_publication_test.cpp common/test/Rsolver_fallback_test.cpp \
common/test/Rgetrf_gpu_test.cpp common/test/Rgetrf_gpu_device_test.cu \
gebrd/dispatch.h gebrd/device.h gebrd/kernels.cuh gebrd/brd.cpp gebrd/Rgebrd_gpu_device_test.cpp \
sytrd/dispatch.h sytrd/device.h sytrd/kernels.cuh sytrd/host.cpp sytrd/Rsytrd_gpu_device_test.cpp \
common/test/Rpotrf_gpu_test.cpp common/test/Rpotrf_gpu_device_test.cu \
common/Rqr.cpp common/Rqr_device.h common/Rqr_kernels.cuh common/Rqr_dispatch.h common/test/Rqr_gpu_device_test.cpp \
common/lapack_cuda_policy.h common/CUDA_DEFAULTS.md common/test/lapack_cuda_policy_test.cpp \
common/test/dispatch_hash.cpp common/test/dispatch_hash.py common/test/dispatch_expected.h common/test/paired_gesv.sh \
common/eigen_cuda_policy.h common/cuda_host_memory.h common/test/eigen_cuda_driver_test.cpp \
common/bdsqr_cuda_config.h common/bdsqr_cuda_dispatch.h common/Rbdsqr_cuda_entry.cuh common/test/Rbdsqr_gpu_device_test.cpp \
common/steqr_cuda_config.h common/steqr_cuda_dispatch.h \
common/resident_steqr.h common/rotation_ring.cuh \
common/resident_rotations.h common/resident_rotations.cuh common/Rsteqr_cuda_entry.cuh common/test/Rsteqr_gpu_device_test.cpp
