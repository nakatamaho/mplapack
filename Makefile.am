SUBDIRS = external mpblas mplapack
if ENABLE_TEST
SUBDIRS += mpblas/test
endif
if ENABLE_BENCHMARK
SUBDIRS += benchmark
endif
if !DISABLE_EXAMPLES
SUBDIRS += examples
endif

ACLOCAL_AMFLAGS = -I m4

# Private calibration workers, independent of ENABLE_BENCHMARK.
calibdir = $(libexecdir)/mplapack
calib_PROGRAMS =
calib_flags = -DCALIB_VERSION=\"$(PACKAGE_VERSION)\" -I$(top_builddir)/include -I$(top_srcdir)/include -I$(QD_INCLUDEDIR) $(CUDA_CFLAGS) $(DD_CXXFLAGS) $(OPENMP_CXXFLAGS)
calib_libs = $(CUDA_LIBS) -lcublas -lcudart $(QD_LIBADD) $(DYLD) $(OPENMP_LIBS)
calib_ldflags = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)
if ENABLE_DD_CUDA
calib_PROGRAMS += calibrate_dd
calibrate_dd_SOURCES = benchmark/calibrate.cpp
calibrate_dd_CXXFLAGS = $(calib_flags) -DMPLAPACK_BUILD_WITH_DD
calibrate_dd_LDFLAGS = $(calib_ldflags)
calibrate_dd_LDADD = mpblas/optimized/dd/cuda/libmplapack_dd_opt_cuda.la $(calib_libs)
endif
if ENABLE_TD_CUDA
calib_PROGRAMS += calibrate_td
calibrate_td_SOURCES = benchmark/calibrate.cpp
calibrate_td_CXXFLAGS = $(calib_flags) -DMPLAPACK_BUILD_WITH_TD
calibrate_td_LDFLAGS = $(calib_ldflags)
calibrate_td_LDADD = mpblas/optimized/td/cuda/libmplapack_td_opt_cuda.la $(calib_libs)
endif
if ENABLE_QD_CUDA
calib_PROGRAMS += calibrate_qd
calibrate_qd_SOURCES = benchmark/calibrate.cpp
calibrate_qd_CXXFLAGS = $(calib_flags) -DMPLAPACK_BUILD_WITH_QD
calibrate_qd_LDFLAGS = $(calib_ldflags)
calibrate_qd_LDADD = mpblas/optimized/qd/cuda/libmplapack_qd_opt_cuda.la $(calib_libs)
endif
if ENABLE_DD_CUDA
bin_SCRIPTS = benchmark/mplapack_cuda_calibrate
else
if ENABLE_TD_CUDA
bin_SCRIPTS = benchmark/mplapack_cuda_calibrate
else
if ENABLE_QD_CUDA
bin_SCRIPTS = benchmark/mplapack_cuda_calibrate
endif
endif
endif

miscdir = $(prefix)/misc
dist_misc_SCRIPTS = \
misc/cpu_os_detection.sh \
misc/check_unique_symbols.sh \
misc/check_cuda_precision_symbols.sh \
misc/check_source_manifests.sh \
misc/gen_blas_column_variants.py \
misc/gen_blas_l2_ranges.py \
misc/gen_blas_l2_gpu.py \
misc/gen_blas_l1_reductions.py \
misc/gen_blas1_cuda_dispatchers.py \
misc/gen_blas_tri_solves.py \
misc/gen_blas_tri_cuda.py \
misc/gen_blas_device_reference.py \
misc/gen_inverse_device_reference.py \
misc/check_mpfr_shared_load.py \
misc/check_mpfr_elf_dependencies.sh \
misc/check_mpfr_pkgconfig.sh \
misc/check_backend_shared_load.py \
misc/check_backend_elf_dependencies.sh \
misc/check_backend_pkgconfig.sh \
misc/check_backend_support_libraries.sh

MPLAPACK_UNIQUE_SYMBOL_ARCHIVES =
if ENABLE_GMP
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_gmp.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/gmp/.libs/libmplapack_gmp_opt.a
endif
if ENABLE_MPFR
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_mpfr.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/mpfr/.libs/libmplapack_mpfr_opt.a
if ENABLE_MPFR_CUDA
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/mpfr/cuda/.libs/libmplapack_mpfr_opt_cuda.a
endif
endif
if ENABLE_QD
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_qd.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/qd/.libs/libmplapack_qd_opt.a
endif
if ENABLE_DD
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_dd.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/dd/.libs/libmplapack_dd_opt.a
if ENABLE_CUDA
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/dd/cuda/.libs/libmplapack_dd_opt_cuda.a
endif
endif
if ENABLE_TD
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_td.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/td/.libs/libmplapack_td_opt.a
endif

if ENABLE_DOUBLE
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_double.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/double/.libs/libmplapack_double_opt.a
endif
if ENABLE_BINARY80
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_binary80.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/binary80/.libs/libmplapack_binary80_opt.a
endif
if ENABLE_BINARY128
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mplapack/reference/.libs/libmplapack_binary128.a
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/binary128/.libs/libmplapack_binary128_opt.a
if ENABLE_OPENCL_BINARY128
MPLAPACK_UNIQUE_SYMBOL_ARCHIVES += $(top_builddir)/mpblas/optimized/binary128/opencl/.libs/libmplapack_binary128_opt_opencl.a
endif
endif

if IS_MACOS
QD_SHARED_LOAD = CC="$(CC)" $(SHELL) $(top_srcdir)/misc/check_macos_shared_load.sh $(top_srcdir)/misc/check_shared_load.c build "$(QD_LIBDIR)"
else
QD_SHARED_LOAD = $(PYTHON3) $(top_srcdir)/misc/check_backend_shared_load.py
endif

check-local:
	CXX="$(CXX)" NM="$(NM)" OBJDUMP="$(OBJDUMP)" \
	  $(SHELL) $(top_srcdir)/misc/check_unique_symbols.sh $(MPLAPACK_UNIQUE_SYMBOL_ARCHIVES)
	$(SHELL) $(top_srcdir)/misc/check_source_manifests.sh $(top_srcdir)
if ENABLE_MPFR
if HAVE_PYTHON3
	@for mpfr_dir in \
		$(top_builddir)/mplapack/reference/.libs \
		$(top_builddir)/mpblas/optimized/mpfr/.libs; do \
		for mpfr_lib in \
			"$$mpfr_dir"/libmplapack_mpfr.so* \
			"$$mpfr_dir"/libmplapack_mpfr.dylib \
			"$$mpfr_dir"/libmplapack_mpfr.*.dylib \
			"$$mpfr_dir"/libmplapack_mpfr.dll \
			"$$mpfr_dir"/libmplapack_mpfr_opt.so* \
			"$$mpfr_dir"/libmplapack_mpfr_opt.dylib \
			"$$mpfr_dir"/libmplapack_mpfr_opt.*.dylib \
			"$$mpfr_dir"/libmplapack_mpfr_opt.dll; do \
			if test -f "$$mpfr_lib"; then \
				runtime_dirs="$(top_builddir)/mplapack/reference/.libs:$(top_builddir)/mpblas/optimized/mpfr/.libs:$(MPC_LIBDIR):$(MPFR_LIBDIR):$(GMP_LIBDIR)"; \
				LD_LIBRARY_PATH="$$runtime_dirs$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH}" \
				DYLD_LIBRARY_PATH="$$runtime_dirs$${DYLD_LIBRARY_PATH:+:$$DYLD_LIBRARY_PATH}" \
				PATH="$$runtime_dirs$${runtime_dirs:+:}$$PATH" \
				$(PYTHON3) $(top_srcdir)/misc/check_mpfr_shared_load.py "$$mpfr_lib" || exit $$?; \
				$(SHELL) $(top_srcdir)/misc/check_mpfr_elf_dependencies.sh "$$mpfr_lib" || test $$? -eq 77; \
			fi; \
		done; \
	done
endif
endif

if HAVE_PYTHON3
if ENABLE_GMP
	@for backend_lib in \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_gmp.so* \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_gmp.dylib \
		$(top_builddir)/mpblas/optimized/gmp/.libs/libmplapack_gmp_opt.so* \
		$(top_builddir)/mpblas/optimized/gmp/.libs/libmplapack_gmp_opt.dylib; do \
			if test -f "$$backend_lib"; then \
				runtime_dirs="$(top_builddir)/mplapack/reference/.libs:$(top_builddir)/mpblas/optimized/gmp/.libs:$(GMP_LIBDIR)"; \
				LD_LIBRARY_PATH="$$runtime_dirs$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH}" \
				DYLD_LIBRARY_PATH="$$runtime_dirs$${DYLD_LIBRARY_PATH:+:$$DYLD_LIBRARY_PATH}" \
				$(PYTHON3) $(top_srcdir)/misc/check_backend_shared_load.py "$$backend_lib" || exit $$?; \
				$(SHELL) $(top_srcdir)/misc/check_backend_elf_dependencies.sh "$$backend_lib" gmp || test $$? -eq 77; \
			fi; \
		done
endif
if ENABLE_QD
	@for backend_lib in \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_qd.so* \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_qd.dylib \
		$(top_builddir)/mpblas/optimized/qd/.libs/libmplapack_qd_opt.so* \
		$(top_builddir)/mpblas/optimized/qd/.libs/libmplapack_qd_opt.dylib; do \
			if test -f "$$backend_lib"; then \
				runtime_dirs="$(top_builddir)/mplapack/reference/.libs:$(top_builddir)/mpblas/optimized/qd/.libs:$(QD_LIBDIR)"; \
				LD_LIBRARY_PATH="$$runtime_dirs$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH}" \
				DYLD_LIBRARY_PATH="$$runtime_dirs$${DYLD_LIBRARY_PATH:+:$$DYLD_LIBRARY_PATH}" \
				$(QD_SHARED_LOAD) "$$backend_lib" || exit $$?; \
				$(SHELL) $(top_srcdir)/misc/check_backend_elf_dependencies.sh "$$backend_lib" qd || test $$? -eq 77; \
			fi; \
		done
endif
if ENABLE_DD
	@for backend_lib in \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_dd.so* \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_dd.dylib \
		$(top_builddir)/mpblas/optimized/dd/.libs/libmplapack_dd_opt.so* \
		$(top_builddir)/mpblas/optimized/dd/.libs/libmplapack_dd_opt.dylib; do \
			if test -f "$$backend_lib"; then \
				runtime_dirs="$(top_builddir)/mplapack/reference/.libs:$(top_builddir)/mpblas/optimized/dd/.libs:$(QD_LIBDIR)"; \
				LD_LIBRARY_PATH="$$runtime_dirs$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH}" \
				DYLD_LIBRARY_PATH="$$runtime_dirs$${DYLD_LIBRARY_PATH:+:$$DYLD_LIBRARY_PATH}" \
				$(QD_SHARED_LOAD) "$$backend_lib" || exit $$?; \
				$(SHELL) $(top_srcdir)/misc/check_backend_elf_dependencies.sh "$$backend_lib" qd || test $$? -eq 77; \
			fi; \
		done
endif
if ENABLE_TD
	@for backend_lib in \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_td.so* \
		$(top_builddir)/mplapack/reference/.libs/libmplapack_td.dylib \
		$(top_builddir)/mpblas/optimized/td/.libs/libmplapack_td_opt.so* \
		$(top_builddir)/mpblas/optimized/td/.libs/libmplapack_td_opt.dylib; do \
			if test -f "$$backend_lib"; then \
				runtime_dirs="$(top_builddir)/mplapack/reference/.libs:$(top_builddir)/mpblas/optimized/td/.libs:$(QD_LIBDIR)"; \
				LD_LIBRARY_PATH="$$runtime_dirs$${LD_LIBRARY_PATH:+:$$LD_LIBRARY_PATH}" \
				DYLD_LIBRARY_PATH="$$runtime_dirs$${DYLD_LIBRARY_PATH:+:$$DYLD_LIBRARY_PATH}" \
				$(QD_SHARED_LOAD) "$$backend_lib" || exit $$?; \
				$(SHELL) $(top_srcdir)/misc/check_backend_elf_dependencies.sh "$$backend_lib" qd || test $$? -eq 77; \
			fi; \
		done
endif
endif

if ENABLE_TEST
	$(SHELL) $(top_srcdir)/misc/check_backend_support_libraries.sh \
	  $(top_builddir) $(top_srcdir) $(GMP_LIBDIR) $(QD_LIBDIR)
endif

# distcheck runs this after install. The installed probe has no build RPATH.
if IS_MACOS
installcheck-local:
	@set -e; for flavor in qd dd td; do \
		for build_lib in \
		  "$(top_builddir)/mplapack/reference/.libs/libmplapack_$$flavor.dylib" \
		  "$(top_builddir)/mpblas/optimized/$$flavor/.libs/libmplapack_$${flavor}_opt.dylib"; do \
			if test -f "$$build_lib"; then \
				CC="$(CC)" $(SHELL) $(top_srcdir)/misc/check_macos_shared_load.sh \
				  $(top_srcdir)/misc/check_shared_load.c installed "" \
				  "$(DESTDIR)$(libdir)/$${build_lib##*/}"; \
			fi; \
		done; \
	done
endif

mplapack_includedir = $(includedir)/mplapack
mplapack_include_HEADERS = \
    include/blas.h \
    include/lapack.h \
    include/blaswrapper.h \
    include/mplapack_gmpfrxx_mkII_config.h

if ENABLE_DD
mplapack_include_HEADERS += \
    include/mpblas_dd.h \
    include/mplapack_arithmetic_params_dd.h \
    include/mplapack_dd.h \
    include/mplapack_utils_dd.h
endif

if ENABLE_TD
mplapack_include_HEADERS += \
    include/mpblas_td.h \
    include/mplapack_arithmetic_params_td.h \
    include/mplapack_td.h \
    include/mplapack_utils_td.h
endif

if ENABLE_GMP
mplapack_include_HEADERS += \
    include/mpblas_gmp.h \
    include/mplapack_arithmetic_params_gmp.h \
    include/mplapack_gmp.h \
    include/mplapack_utils_gmp.h
endif

if ENABLE_QD
mplapack_include_HEADERS += \
    include/mpblas_qd.h \
    include/mplapack_arithmetic_params_qd.h \
    include/mplapack_qd.h \
    include/mplapack_utils_qd.h
endif

if ENABLE_MPFR
mplapack_include_HEADERS += \
    include/mpblas_mpfr.h \
    include/mplapack_arithmetic_params_mpfr.h \
    include/mplapack_mpfr.h \
    include/mplapack_mpfr_precision.h \
    include/mplapack_utils_mpfr.h
endif

if ENABLE_DOUBLE
mplapack_include_HEADERS += \
    include/mpblas_double.h \
    include/mplapack_arithmetic_params_double.h \
    include/mplapack_utils_double.h \
    include/mplapack_double.h
endif

if ENABLE_BINARY80
mplapack_include_HEADERS += \
    include/mpblas_binary80.h \
    include/mplapack_arithmetic_params_binary80.h \
    include/mplapack_binary80.h \
    include/mplapack_utils_binary80.h
endif

if ENABLE_BINARY128
mplapack_include_HEADERS += \
    include/mpblas_binary128.h \
    include/mplapack_arithmetic_params_binary128.h \
    include/mplapack_binary128.h \
    include/mplapack_utils_binary128.h
endif

# Accelerator entry points (misc/gen_accelerator_headers.py)
if ENABLE_CUDA
mplapack_include_HEADERS += include/mpblas_dd_cuda.h
endif
if ENABLE_TD_CUDA
mplapack_include_HEADERS += include/mpblas_td_cuda.h
endif
if ENABLE_QD_CUDA
mplapack_include_HEADERS += include/mpblas_qd_cuda.h
endif
if ENABLE_MPFR_CUDA
mplapack_include_HEADERS += include/mpblas_mpfr_cuda.h
endif
if ENABLE_OPENCL_BINARY128
mplapack_include_HEADERS += include/mpblas_binary128_opencl.h
endif

nodist_mplapack_include_HEADERS = include/mplapack_config.h

# Internal headers used by tests/benchmarks; keep them in dist tarballs.
noinst_HEADERS = \
    include/mplapack_arithmetic_params.h \
    include/mplapack_lartg.h \
    include/mplapack_debug.h \
    include/mplapack_utils.h \
    include/mpblas.h \
    include/mplapack.h \
    include/mplapack_generic.h \
    include/mplapack_compare_debug.h \
    include/mplapack_gmpfrxx_binary_adapters.h \
    include/mplapack_print_double.h \
    include/mplapack_hex_helpers.h \
    include/mplapack_print.h \
    include/mplapack_common_sslct.h \
    include/mplapack_common_mn.h \
    include/mplapack_benchmark.h \
    include/mplapack_benchmark_binary128.h \
    include/mplapack_benchmark_binary80.h \
    include/mplapack_benchmark_dd.h \
    include/mplapack_benchmark_double.h \
    include/mplapack_benchmark_gmp.h \
    include/mplapack_benchmark_mpfr.h \
    include/mplapack_benchmark_qd.h \
    include/mplapack_benchmark_td.h \
    include/mplapack_matgen.h \
    include/mplapack_matgen_binary128.h \
    include/mplapack_matgen_binary80.h \
    include/mplapack_matgen_dd.h \
    include/mplapack_matgen_double.h \
    include/mplapack_matgen_gmp.h \
    include/mplapack_matgen_mpfr.h \
    include/mplapack_matgen_qd.h \
    include/mplapack_matgen_td.h \
    include/mplapack_lin.h \
    include/mplapack_lin_binary128.h \
    include/mplapack_lin_binary80.h \
    include/mplapack_lin_dd.h \
    include/mplapack_lin_double.h \
    include/mplapack_lin_gmp.h \
    include/mplapack_lin_mpfr.h \
    include/mplapack_lin_qd.h \
    include/mplapack_lin_td.h \
    include/mplapack_eig.h \
    include/mplapack_eig_binary128.h \
    include/mplapack_eig_binary80.h \
    include/mplapack_eig_dd.h \
    include/mplapack_eig_double.h \
    include/mplapack_eig_gmp.h \
    include/mplapack_eig_mpfr.h \
    include/mplapack_eig_qd.h \
    include/mplapack_eig_td.h

MPLAPACK_PKGCONFIG_FILES =
if ENABLE_GMP
MPLAPACK_PKGCONFIG_FILES += mplapack_gmp.pc mplapack_gmp_opt.pc
endif
if ENABLE_MPFR
MPLAPACK_PKGCONFIG_FILES += mplapack_mpfr.pc mplapack_mpfr_opt.pc
if ENABLE_MPFR_CUDA
MPLAPACK_PKGCONFIG_FILES += mplapack_mpfr_opt_cuda.pc
endif
endif
if ENABLE_QD
MPLAPACK_PKGCONFIG_FILES += mplapack_qd.pc mplapack_qd_opt.pc
endif
if ENABLE_DD
MPLAPACK_PKGCONFIG_FILES += mplapack_dd.pc mplapack_dd_opt.pc
if ENABLE_CUDA
MPLAPACK_PKGCONFIG_FILES += mplapack_dd_opt_cuda.pc
endif
endif
if ENABLE_TD
MPLAPACK_PKGCONFIG_FILES += mplapack_td.pc mplapack_td_opt.pc
endif
if ENABLE_DOUBLE
MPLAPACK_PKGCONFIG_FILES += mplapack_double.pc mplapack_double_opt.pc
endif
if ENABLE_BINARY80
MPLAPACK_PKGCONFIG_FILES += mplapack_binary80.pc mplapack_binary80_opt.pc
endif
if ENABLE_BINARY128
MPLAPACK_PKGCONFIG_FILES += mplapack_binary128.pc mplapack_binary128_opt.pc
if ENABLE_OPENCL_BINARY128
MPLAPACK_PKGCONFIG_FILES += mplapack_binary128_opt_opencl.pc
endif
endif

pkgconfigdir = $(libdir)/pkgconfig
pkgconfig_DATA = $(MPLAPACK_PKGCONFIG_FILES)
CLEANFILES = $(MPLAPACK_PKGCONFIG_FILES)

$(MPLAPACK_PKGCONFIG_FILES): cmake/mplapack.pc.cmake.in
	@pc_name='$@'; \
	pc_name=$${pc_name%.pc}; \
	pc_flavor=$${pc_name#mplapack_}; \
	pc_requires=; \
	pc_requires_private=; \
	pc_cflags_extra=; \
	pc_libs_extra=; \
	pc_libs_private=; \
	case "$$pc_name" in \
	    mplapack_mpfr|mplapack_mpfr_opt|mplapack_mpfr_opt_cuda) \
	        pc_requires='mpc mpfr gmp'; \
	        pc_cflags_extra='$(GMP_PC_CFLAGS)'; \
	        case "$$pc_name" in \
	            mplapack_mpfr_opt_cuda) pc_libs_private='$(CUDA_LIBS) -lcudart';; \
	        esac;; \
	    mplapack_gmp|mplapack_gmp_opt) \
	        pc_requires='$(GMP_PC_REQUIRES)'; \
	        pc_cflags_extra='$(GMP_PC_CFLAGS)'; \
	        pc_libs_extra='$(GMP_PC_LIBS)';; \
	    mplapack_qd|mplapack_qd_opt|mplapack_dd|mplapack_dd_opt|mplapack_dd_opt_cuda|mplapack_td|mplapack_td_opt) \
	        pc_requires='$(QD_PC_REQUIRES)'; \
	        pc_cflags_extra='$(QD_PC_CFLAGS)'; \
	        pc_libs_extra='$(QD_PC_LIBS)'; \
	        case "$$pc_name" in \
	            mplapack_qd|mplapack_qd_opt|mplapack_dd|mplapack_dd_opt|mplapack_td|mplapack_td_opt) \
	                pc_libs_private='$(QD_PC_LIBS_PRIVATE)';; \
	            mplapack_dd_opt_cuda) \
	                pc_libs_private='$(QD_PC_LIBS_PRIVATE) $(CUDA_LIBS) -lcudart';; \
	        esac;; \
	esac; \
	case "$$pc_name" in \
	    *_opt|*_opt_cuda|*_opt_opencl) pc_libs_private="$$pc_libs_private $(OPENMP_LIBS)";; \
	esac; \
	sed -e 's|@PC_PREFIX@|$(prefix)|g' \
	    -e 's|@PC_LIBDIR@|$(libdir)|g' \
	    -e 's|@PC_INCLUDEDIR@|$(includedir)/mplapack|g' \
	    -e "s|@PC_NAME@|$$pc_name|g" \
	    -e "s|@PC_FLAVOR@|$$pc_flavor|g" \
	    -e 's|@PC_DESCRIPTION@|$(PACKAGE_DESCRIPTION)|g' \
	    -e 's|@PC_VERSION@|$(PACKAGE_VERSION)|g' \
	    -e "s|@PC_REQUIRES@|$$pc_requires|g" \
	    -e "s|@PC_REQUIRES_PRIVATE@|$$pc_requires_private|g" \
	    -e "s|@PC_CFLAGS_EXTRA@|$$pc_cflags_extra|g" \
	    -e "s|@PC_LIBS_EXTRA@|$$pc_libs_extra|g" \
	    -e "s|@PC_LIBS_PRIVATE@|$$pc_libs_private|g" \
	    $(srcdir)/cmake/mplapack.pc.cmake.in > '$@'

EXTRA_DIST = cmake/MplapackSolverTests.cmake cmake/MplapackInverseTests.cmake cmake/MplapackMpfrStackTests.cmake \
benchmark/README.Rfactor.md benchmark/README.calibrate.md \
benchmark/factor_input.h benchmark/test_calibrate.py benchmark/mplapack_cuda_calibrate \
mplapack/optimized/common/test/README.md \
backends.txt \
misc/check_shared_load.c \
misc/check_macos_shared_load.sh \
cmake/mplapack.pc.cmake.in \
cmake/tests/CMakeLists.txt \
cmake/tests/consume/CMakeLists.txt \
cmake/tests/ComparePkgConfig.cmake \
cmake/tests/RelocatePkgConfig.cmake \
cmake/tests/consume/main.cpp \
cmake/tests/consume/mpfr_main.cpp \
include/mplapack_mpfr_precision.h \
misc/mpfr_pkgconfig_consumer.cpp \
misc/check_mpfr_shared_load.py \
misc/check_mpfr_elf_dependencies.sh \
misc/check_mpfr_pkgconfig.sh \
misc/check_backend_shared_load.py \
misc/check_backend_elf_dependencies.sh \
misc/check_backend_pkgconfig.sh \
misc/check_backend_support_libraries.sh \
misc/check_backend_support_install.sh \
misc/check_test_override_link.sh \
misc/check_test_link_order.sh \
misc/check_backend_initializer.sh \
misc/test_backend_initializer.cpp \
misc/test_mingw_override.cpp \
misc/test_override_link.cpp \
misc/test_override_error.in \
misc/README.test-override-qa.md \
misc/backend_gmp_pkgconfig_consumer.cpp \
misc/backend_qd_pkgconfig_consumer.cpp \
misc/backend_dd_pkgconfig_consumer.cpp \
misc/backend_td_pkgconfig_consumer.cpp \
benchmark/Rgetrf1.plt.in \
benchmark/Rgetrf2.plt.in \
benchmark/Rgetrf3.plt.in \
benchmark/Rgetrf_cuda.plt.in \
benchmark/Rpotrf1.plt.in \
benchmark/Rpotrf2.plt.in \
benchmark/Rpotrf3.plt.in \
benchmark/Rpotrf_cuda.plt.in \
benchmark/benchall.sh \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_01.txt \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_02.txt \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_03.txt \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_04.txt \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_05.txt \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_06.txt \
examples/mplapack/04_NonsymmetricEigenproblems/Matrix_07.txt \
examples/mplapack/05_SingularValueDecomposition/Matrix_01.txt \
examples/mplapack/05_SingularValueDecomposition/Matrix_02.txt \
examples/mplapack/05_SingularValueDecomposition/Matrix_03.txt \
examples/mpblas/Makefile.linux.inteloneAPI.in \
examples/mpblas/generic/Makefile.linux.inteloneAPI.in \
examples/mplapack/generic/Makefile.linux.inteloneAPI.in \
examples/mplapack/00_GeneralLinearEquations/Makefile.linux.inteloneAPI.in \
examples/mplapack/01_PositiveDefiniteLinearEquations/Makefile.linux.inteloneAPI.in \
examples/mplapack/02_LeastSquares/Makefile.linux.inteloneAPI.in \
examples/mplapack/03_SymmetricEigenproblems/Makefile.linux.inteloneAPI.in \
examples/mplapack/04_NonsymmetricEigenproblems/Makefile.linux.inteloneAPI.in \
examples/mplapack/05_SingularValueDecomposition/Makefile.linux.inteloneAPI.in \
examples/mplapack/06_SymmetricIndefiniteLinearEquations/Makefile.linux.inteloneAPI.in \
examples/mplapack/07_GeneralizedSymmetricDefiniteEigenproblems/Makefile.linux.inteloneAPI.in \
examples/mplapack/08_GeneralizedNonsymmetricEigenproblems/Makefile.linux.inteloneAPI.in \
examples/mplapack/09_GeneralizedSingularValueDecomposition/Makefile.linux.inteloneAPI.in \
examples/mplapack/90_PrecisionComparison/Makefile.linux.inteloneAPI.in \
external/dlfcn-win32/Makefile.in \
external/dlfcn-win32/Makefile.am \
external/dlfcn-win32/download/dlfcn-win32-1.4.2.tar.gz \
external/cmake/bootstrap.sh \
external/cmake/download/cmake-3.20.6.tar.gz \
external/distfiles.sha256 \
external/gmp/Makefile.am \
external/gmp/Makefile.in \
external/gmp/download/gmp-6.3.0.tar.xz \
external/gmp/patches/gcc-15.patch \
external/gmp/patches/gmp-6.3.0_libtool-2.4.7.patch \
external/gmp/patches/gmp-6.3.0_mingw-gcc-wrapper-dll.patch \
external/lapack/Makefile.am \
external/lapack/Makefile.in \
external/lapack/download/lapack-3.12.1.tar.gz \
external/lapack/download/lapack-3.9.1.tar.gz \
external/lapack/patches/3.12.1/patch-cabs1_unification \
external/lapack/patches/3.12.1/patch-cabsmax \
external/lapack/patches/3.12.1/patch-claghe-zero-leading \
external/lapack/patches/3.12.1/patch-fix-testparameters \
external/lapack/patches/3.12.1/patch-iseed \
external/lapack/patches/3.12.1/patch-mingw \
external/lapack/patches/3.12.1/patch-print \
external/lapack/patches/3.12.1/patch-redundant-dble-real \
external/lapack/patches/3.12.1/patch-stebz-error-propagation \
external/lapack/patches/3.12.1/patch-trsyl3-ldswork-overwrite \
external/lapack/patches/3.12.1/patch-tsqr01-cq-residual \
external/lapack/patches/3.12.1/patch-xERRTSQR.f \
external/lapack/patches/3.12.1/patch-xLAQP2RK.f \
external/lapack/patches/3.12.1/patch-xpgvx-info-to-iinfo \
external/lapack/patches/3.12.1/patch-zunbdb3-conjugate-x21 \
external/lapack/patches/3.12.1/patch-zlaghe-zero-leading \
external/lapack/patches/3.12.1/patch-gghd3-initz-lwork \
external/lapack/patches/3.12.1/patch-xxxGVD.f \
external/lapack/patches/3.9.1/patch-ddrvst.f \
external/lapack/patches/3.9.1/patch-ddrvst2stg.f \
external/lapack/patches/3.9.1/patch-dlatm4.f \
external/lapack/patches/3.9.1/patch-iseed \
external/lapack/patches/3.9.1/patch-mic \
external/lapack/patches/3.9.1/patch-mingw \
external/lapack/patches/3.9.1/patch-print \
external/lapack/patches/3.9.1/patch-zchkhe_aa_2stage.f \
external/lapack/patches/3.9.1/patch-zlqt04.f \
external/lapack/patches/3.9.1/patch-zlqt05.f \
external/lapack/patches/3.9.1/patch-ztsqr01.f \
external/lapack/patches/3.9.1/print.c \
external/lapack/patches/print.c \
external/mpc/Makefile.am \
external/mpc/Makefile.in \
external/mpc/download/mpc-1.4.1.tar.xz \
external/mpc_cuda/Makefile.am \
external/mpc_cuda/Makefile.in \
external/mpc_cuda/download/mpc_cuda-0.0.1-abd9407.tar.xz \
external/mpc_cuda/patches/patch-cu_freal-correctly-rounded-div-sqrt \
external/mpc_cuda/patches/README.md \
external/mpfr/Makefile.am \
external/mpfr/Makefile.in \
external/mpfr/download/allpatches \
external/mpfr/download/mpfr-4.2.2.tar.bz2 \
external/openblas/Makefile.am \
external/openblas/Makefile.in \
external/openblas/download/OpenBLAS-0.3.33.tar.gz \
external/openblas/patches/patch-mingw \
    external/gmpfrxx_mkII/Makefile.am \
    external/gmpfrxx_mkII/download/gmpfrxx_mkII.1.5.0.tar.xz \
    external/qd/Makefile.am \
external/qd/Makefile.in \
external/qd/download/libQD3-1.6.0.tar.gz \
fable/fem.hpp \
fable/noexcept_false.hpp \
fable/fem/do.hpp \
fable/fem/intrinsics.hpp \
fable/fem/arr_size.hpp \
fable/fem/main.hpp \
fable/fem/arr_and_str_indices.hpp \
fable/fem/open_chain.hpp \
fable/fem/format.hpp \
fable/fem/arr.hpp \
fable/fem/major_types.hpp \
fable/fem/data.hpp \
fable/fem/utils/string_to_double_fmt.hpp \
fable/fem/utils/int_types.hpp \
fable/fem/utils/char.hpp \
fable/fem/utils/double_to_string.hpp \
fable/fem/utils/string.hpp \
fable/fem/utils/simple_streams.hpp \
fable/fem/utils/string_to_double.hpp \
fable/fem/utils/path.hpp \
fable/fem/utils/misc.hpp \
fable/fem/utils/real_as_string.hpp \
fable/fem/utils/random.hpp \
fable/fem/utils/token.hpp \
fable/fem/utils/equivalence.hpp \
fable/fem/str_arr_ref.hpp \
fable/fem/size_t.hpp \
fable/fem/read.hpp \
fable/fem/error_utils.hpp \
fable/fem/str_ref.hpp \
fable/fem/file_positioning_chain.hpp \
fable/fem/zero.hpp \
fable/fem/io_exceptions.hpp \
fable/fem/variant.hpp \
fable/fem/intrinsics_extra.hpp \
fable/fem/inquire_chain.hpp \
fable/fem/common.hpp \
fable/fem/arr_ref.hpp \
fable/fem/data_of_type.hpp \
fable/fem/str.hpp \
fable/fem/data_type_star.hpp \
fable/fem/star.hpp \
fable/fem/dimension.hpp \
fable/fem/close_chain.hpp \
fable/fem/stop.hpp \
fable/fem/io.hpp \
fable/fem/write.hpp \
fable/tbxx/error_utils.hpp \
fable/tbxx/libc_backtrace.hpp \
fable/tbxx/optional_copy.hpp \
fable/tbxx/pretty_type_name.hpp \
fable/tbxx/time_accu.hpp \
include/mplapack_symbol_resolver.h \
misc/add_ldlibpath.sh \
misc/ccache_set_min_maxsize.sh \
misc/filter-example-programs.sh \
release/buildtest_tier1_macos_amd64.sh \
release/buildtest_tier1_macos_arm64.sh \
release/buildtest_tier1_mingw64_amd64.sh \
release/buildtest_tier1_ubuntu_amd64.sh \
release/buildtest_tier1_ubuntu_inteloneapi_amd64.sh \
release/buildtest_tier1_ubuntu_arm64.sh \
release/buildtest_tier1_debian_i386.sh \
release/buildtest_tier2_ubuntu2604_cxxstd_arm64.sh \
release/buildtest_tier2_ubuntu2604_cxxstd_amd64.sh \
release/check-installed-benchmarks.sh \
release/check-installed-examples.sh \
release/docker/common/entrypoint.sh \
release/docker/common/tarball-smoke.sh \
release/docker/common/check-fable-reproduction.sh \
release/docker/common/compare-fable-outputs.py \
release/test-fable-comparison.py \
release/docker/distcheck/Dockerfile.debian-i386 \
release/docker/distcheck/Dockerfile.intel \
release/docker/distcheck/Dockerfile.mingw \
release/docker/distcheck/Dockerfile.ubuntu \
release/docker/distcheck/Dockerfile.ubuntu-nvidia \
release/docker/distcheck/Dockerfile.ubuntu24.04.nvidia \
release/docker/distcheck/run-ubuntu-distcheck.sh \
release/docker/distcheck/run-ubuntu-intel-distcheck.sh \
release/docker/distcheck/run-ubuntu-mingw64-distcheck.sh \
release/docker/distcheck/run-ubuntu-nvidia-distcheck.sh \
release/docker/matrix/Dockerfile.alpine \
release/docker/matrix/Dockerfile.cuda \
release/docker/matrix/Dockerfile.debian \
release/docker/matrix/Dockerfile.intel \
release/docker/matrix/Dockerfile.mingw \
release/docker/matrix/Dockerfile.redhat \
release/docker/matrix/Dockerfile.redhat-el8 \
release/docker/matrix/Dockerfile.suse \
release/docker/matrix/run-ubuntu-intel-build.sh \
release/docker/matrix/run-ubuntu-mingw64-build.sh \
release/docker/tarball/Dockerfile.ubuntu \
release/docker/tier2/Dockerfile.ubuntu-cxxstd \
release/docker/tier2/run-ubuntu-cxxstd-build.sh \
release/dist-cache.sh \
release/make-source-snapshot.sh \
release/test-source-preparation.py \
release/run-remote-linux-docker.sh \
release/run-remote-tarball-docker-worker.sh \
release/run-remote-macos.sh \
release/run-remote-targets-by-host.sh \
release/clean-remote-workdirs.sh \
misc/cudalt.py \
misc/fix_dylib_macOS.sh \
misc/num_diff.py \
misc/reconfig.bullseye.sh \
misc/reconfig.macOS.sh \
misc/reconfig.rocky10.sh \
misc/reconfig.ubuntu22.04.intel.sh \
misc/reconfig.ubuntu22.04.mingw64.sh \
misc/reconfig.ubuntu22.04.nvidia.sh \
misc/reconfig.ubuntu22.04.sh \
misc/reconfig.ubuntu24.04.intel.sh \
misc/reconfig.ubuntu24.04.mingw64.sh \
misc/reconfig.ubuntu24.04.nvidia.sh \
misc/reconfig.ubuntu24.04.sh \
misc/reconfig.ubuntu26.04.c++17.sh \
misc/reconfig.ubuntu26.04.c++20.sh \
misc/reconfig.ubuntu26.04.c++23.sh \
misc/reconfig.ubuntu26.04.c++26.sh \
misc/reconfig.ubuntu26.04.gnuc++20.sh \
misc/reconfig.ubuntu26.04.gnuc++23.sh \
misc/reconfig.ubuntu26.04.gnuc++26.sh \
misc/reconfig.ubuntu26.04.intel.sh \
misc/reconfig.ubuntu26.04.mingw64.sh \
misc/reconfig.ubuntu26.04.nvidia.sh \
misc/reconfig.ubuntu26.04.sh \
misc/summarize_mplapack_tests.py \
mpblas/optimized/dd/cuda/dd_real_cuda.h \
mplapack/test/eig/Cbak.in \
mplapack/test/eig/Cbal.in \
mplapack/test/eig/Cbb.in \
mplapack/test/eig/Cdmd.in \
mplapack/test/eig/Cec.in \
mplapack/test/eig/Ced.in \
mplapack/test/eig/Cgbak.in \
mplapack/test/eig/Cgbal.in \
mplapack/test/eig/Cgd.in \
mplapack/test/eig/Cgg.in \
mplapack/test/eig/Csb.in \
mplapack/test/eig/Csg.in \
mplapack/test/eig/Rbak.in \
mplapack/test/eig/Rbal.in \
mplapack/test/eig/Rbb.in \
mplapack/test/eig/Rdmd.in \
mplapack/test/eig/Rec.in \
mplapack/test/eig/Red.in \
mplapack/test/eig/Rgbak.in \
mplapack/test/eig/Rgbal.in \
mplapack/test/eig/Rgd.in \
mplapack/test/eig/Rgg.in \
mplapack/test/eig/Rsb.in \
mplapack/test/eig/Rsg.in \
mplapack/test/eig/csd.in \
mplapack/test/eig/glm.in \
mplapack/test/eig/gqr.in \
mplapack/test/eig/gsv.in \
mplapack/test/eig/lse.in \
mplapack/test/eig/nep.in \
mplapack/test/eig/se2.in \
mplapack/test/eig/sep.in \
mplapack/test/eig/svd.in \
mplapack/test/lin/Ctest.in \
mplapack/test/lin/Ctest_rfp.in \
mplapack/test/lin/Rtest.in \
mplapack/test/lin/Rtest_rfp.in

uninstall-hook:
	-rm -f $(DESTDIR)$(infodir)/dir

distclean-local:
	rm -f $(top_builddir)/external/openblas/Makefile
