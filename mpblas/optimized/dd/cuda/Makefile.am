include $(top_srcdir)/mplapack/reference/accelerator-sources.am

# Layered basename shadowing:
# - cuda/Rgemm.cpp replaces ../Rgemm.cpp; it computes eligible calls on the
#   GPU (Rgemm_bridge_cuda.cpp, Rgemm_gpu_cuda.cu) and otherwise runs the CPU
#   code of ../Rgemm.cpp.
# - ../../common/blas_cuda/R*.cpp replace ../../common/blas/R*.cpp: Level
#   1/2/3 BLAS on the GPU (Rblas_bridge_cuda.cpp), else the CPU code of
#   ../../common/blas/R*_omp.cpp.
# - Rsyrk_legacy_cuda.cu holds the 2010-2011 Rsyrk kernels
#   (MPLAPACK_DD_CUDA_LEGACY=1).
# - *_cuda.* files and split kernels are helpers and never shadow.
MPLAPACK_DD_CUDA_LAPACK_OPTIMIZED_SOURCES =

# -fmad=false: the double-double device arithmetic must not be contracted.
NVCC_DD_CUDA_FLAGS = -std=c++17 -fmad=false -I$(srcdir) -I$(top_builddir)/include -I$(top_srcdir)/include -I$(QD_INCLUDEDIR)

.cu.o:
	$(NVCC) $(NVCC_GLIBC_FEATURE_FLAGS) $(NVCC_DD_CUDA_FLAGS) $(AMPERE_FLAGS) $(HOPPER_FLAGS) -o $@ -c $< $(CUDA_CFLAGS)

.cu.lo:
	$(top_srcdir)/misc/cudalt.py $@ $(NVCC) $(NVCC_GLIBC_FEATURE_FLAGS) $(NVCC_DD_CUDA_FLAGS) --compiler-options=\"$(CFLAGS) $(DEFAULT_INCLUDES) $(INCLUDES) $(AM_CPPFLAGS) $(CPPFLAGS) \" $(AMPERE_FLAGS) $(HOPPER_FLAGS) -c $<

Rgemm_gpu_cuda.lo Rgemm_gpu_cuda.o Rpotrf_gpu_cuda.lo Rpotrf_gpu_cuda.o Rsteqr_gpu_cuda.lo Rsteqr_gpu_cuda.o Rgetrf_gpu_cuda.lo Rgetrf_gpu_cuda.o Rsolver_gpu_cuda.lo Rsolver_gpu_cuda.o Rinverse_gpu_cuda.lo Rinverse_gpu_cuda.o Rqr_gpu_cuda.lo Rqr_gpu_cuda.o: NVCC_DD_CUDA_FLAGS += -Xcompiler=-ffp-contract=off

# Header dependencies of the .cu objects, written by nvcc through
# misc/cudalt.py (automake does not track the .cu.lo suffix rule).
-include $(wildcard *.lo.d)

AMPERE_FLAGS = -gencode arch=compute_80,code=sm_80 -m64 -O3 --ptxas-options=-v
HOPPER_FLAGS = -gencode arch=compute_90,code=sm_90 -m64 -O3 --ptxas-options=-v
NVCC_GLIBC_FEATURE_FLAGS = -U_GNU_SOURCE -D_XOPEN_SOURCE=700

MPLAPACK_DD_CUDA_CPPFLAGS = -I. -I.. -I$(top_srcdir)/include -I$(QD_INCLUDEDIR) $(OPENMP_CXXFLAGS) -DMPLAPACK_BUILD_WITH_DD -DMPLAPACK_ACCELERATOR_LIBRARY=1
Rgebrd_gpu_cuda.lo Rgebrd_gpu_cuda.o Rsytrd_gpu_cuda.lo Rsytrd_gpu_cuda.o: NVCC_DD_CUDA_FLAGS += -Xcompiler=-ffp-contract=off
AM_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS)

lib_LTLIBRARIES = libmplapack_dd_opt_cuda.la
libmplapack_dd_opt_cuda_la_CPPFLAGS = $(CUDA_CFLAGS) -DMPLAPACK_CUDA_THREAD_HELPER $(MPLAPACK_DD_CUDA_CPPFLAGS) -DMPLAPACK_QR_BACKEND=1 -DMPLAPACK_USE_RCHASE
libmplapack_dd_opt_cuda_la_CXXFLAGS = $(DD_CXXFLAGS)
libmplapack_dd_opt_cuda_la_SOURCES = \
../../common/blas_cuda/Rcopy.cpp ../Rcopy_ref.cpp ../openmp/Rcopy_omp.cpp \
../../common/blas_cuda/Rdot.cpp ../Rdot_ref.cpp  ../openmp/Rdot_omp.cpp \
../../common/blas/Rdot_par.cpp \
../Rgemm_ref.cpp ../../common/blas/Rgemm_blocked_omp.cpp ../openmp/Rgemm_NN_omp.cpp ../openmp/Rgemm_NT_omp.cpp ../openmp/Rgemm_TN_omp.cpp ../openmp/Rgemm_TT_omp.cpp \
../../common/blas_cuda/Raxpy.cpp ../Raxpy_ref.cpp ../openmp/Raxpy_omp.cpp \
../../common/blas/Rsyrk_omp.cpp ../../common/blas_cuda/Rsyrk.cpp \
../../common/blas/Rsyr2k_omp.cpp ../../common/blas_cuda/Rsyr2k.cpp \
../../common/blas/Rsymm_omp.cpp ../../common/blas_cuda/Rsymm.cpp \
../../common/blas/Rtrmm_omp.cpp ../../common/blas_cuda/Rtrmm.cpp \
../../common/blas/Rtrsm_omp.cpp ../../common/blas_cuda/Rtrsm.cpp \
../../common/blas/Rgemv_omp.cpp ../../common/blas_cuda/Rgemv.cpp \
../../common/blas/Rsymv_omp.cpp ../../common/blas_cuda/Rsymv.cpp \
../../common/blas/Rtrmv_omp.cpp ../../common/blas_cuda/Rtrmv.cpp \
../../common/blas/Rger_omp.cpp ../../common/blas_cuda/Rger.cpp \
../../common/blas/Rsyr_omp.cpp ../../common/blas_cuda/Rsyr.cpp \
../../common/blas/Rsyr2_omp.cpp ../../common/blas_cuda/Rsyr2.cpp \
../../common/blas/Rscal_omp.cpp ../../common/blas_cuda/Rscal.cpp \
../../common/blas/Rswap_omp.cpp ../../common/blas_cuda/Rswap.cpp \
../../common/blas/Rrot_omp.cpp ../../common/blas_cuda/Rrot.cpp \
../../common/blas/Rgemmtr_omp.cpp ../../common/blas_cuda/Rgemmtr.cpp \
../../common/blas/Cgemm_omp.cpp ../../common/blas_cuda/Cgemm.cpp \
../../common/blas/Csymm_omp.cpp ../../common/blas_cuda/Csymm.cpp \
../../common/blas/Chemm_omp.cpp ../../common/blas_cuda/Chemm.cpp \
../../common/blas/Ctrmm_omp.cpp ../../common/blas_cuda/Ctrmm.cpp \
../../common/blas/Ctrsm_omp.cpp ../../common/blas_cuda/Ctrsm.cpp \
../../common/blas/Cgemv_omp.cpp ../../common/blas_cuda/Cgemv.cpp \
../../common/blas/Cgeru_omp.cpp ../../common/blas_cuda/Cgeru.cpp \
../../common/blas/Cgerc_omp.cpp ../../common/blas_cuda/Cgerc.cpp \
../../common/blas/Caxpy_omp.cpp ../../common/blas_cuda/Caxpy.cpp \
../../common/blas/Ccopy_omp.cpp ../../common/blas_cuda/Ccopy.cpp \
../../common/blas/Cscal_omp.cpp ../../common/blas_cuda/Cscal.cpp \
../../common/blas/CRscal_omp.cpp ../../common/blas_cuda/CRscal.cpp \
../../common/blas/Cswap_omp.cpp ../../common/blas_cuda/Cswap.cpp \
../../common/blas/CRrot_omp.cpp ../../common/blas_cuda/CRrot.cpp \
../../common/blas/Csyrk_omp.cpp ../../common/blas_cuda/Csyrk.cpp \
../../common/blas/Cherk_omp.cpp ../../common/blas_cuda/Cherk.cpp \
../../common/blas/Csyr2k_omp.cpp ../../common/blas_cuda/Csyr2k.cpp \
../../common/blas/Cher2k_omp.cpp ../../common/blas_cuda/Cher2k.cpp \
../../common/blas/Cgemmtr_omp.cpp ../../common/blas_cuda/Cgemmtr.cpp \
../../common/blas_cuda/Rtrsv.cpp ../../common/blas/Rtrsv_omp.cpp \
../../common/blas_cuda/Ctrsv.cpp ../../common/blas/Ctrsv_omp.cpp \
../../common/blas/Cher_omp.cpp ../../common/blas_cuda/Cher.cpp \
../../common/blas/Cher2_omp.cpp ../../common/blas_cuda/Cher2.cpp \
../../common/blas_cuda/Cdotc.cpp ../../common/blas/Cdotc_omp.cpp \
../../common/blas_cuda/Cdotu.cpp ../../common/blas/Cdotu_omp.cpp \
../../common/blas_cuda/Cgbmv.cpp ../../common/blas/Cgbmv_omp.cpp \
../../common/blas_cuda/Chbmv.cpp ../../common/blas/Chbmv_omp.cpp \
../../common/blas_cuda/Chemv.cpp ../../common/blas/Chemv_omp.cpp \
../../common/blas_cuda/Chpmv.cpp ../../common/blas/Chpmv_omp.cpp \
../../common/blas_cuda/Chpr.cpp ../../common/blas/Chpr_omp.cpp \
../../common/blas_cuda/Chpr2.cpp ../../common/blas/Chpr2_omp.cpp \
../../../reference/Crotg.cpp \
../../common/blas_cuda/Ctbmv.cpp ../../common/blas/Ctbmv_omp.cpp \
../../common/blas_cuda/Ctbsv.cpp ../../common/blas/Ctbsv_omp.cpp \
../../common/blas_cuda/Ctpmv.cpp ../../common/blas/Ctpmv_omp.cpp \
../../common/blas_cuda/Ctpsv.cpp ../../common/blas/Ctpsv_omp.cpp \
../../common/blas_cuda/Ctrmv.cpp ../../common/blas/Ctrmv_omp.cpp \
../../../reference/Mlsame.cpp \
../../../reference/Mxerbla.cpp \
../../../reference/RCabs1.cpp \
../../common/blas_cuda/RCasum.cpp ../../common/blas/RCasum_omp.cpp \
../../common/blas_cuda/RCnrm2.cpp ../../common/blas/RCnrm2_omp.cpp \
../../common/blas_cuda/Rasum.cpp ../../common/blas/Rasum_omp.cpp \
../../common/blas_cuda/Rgbmv.cpp ../../common/blas/Rgbmv_omp.cpp \
../../common/blas_cuda/Rnrm2.cpp ../../common/blas/Rnrm2_omp.cpp \
../../../reference/Rrotg.cpp \
../../../reference/Rrotm.cpp \
../../../reference/Rrotmg.cpp \
../../common/blas_cuda/Rsbmv.cpp ../../common/blas/Rsbmv_omp.cpp \
../../common/blas_cuda/Rspmv.cpp ../../common/blas/Rspmv_omp.cpp \
../../common/blas_cuda/Rspr.cpp ../../common/blas/Rspr_omp.cpp \
../../common/blas_cuda/Rspr2.cpp ../../common/blas/Rspr2_omp.cpp \
../../common/blas_cuda/Rtbmv.cpp ../../common/blas/Rtbmv_omp.cpp \
../../common/blas_cuda/Rtbsv.cpp ../../common/blas/Rtbsv_omp.cpp \
../../common/blas_cuda/Rtpmv.cpp ../../common/blas/Rtpmv_omp.cpp \
../../common/blas_cuda/Rtpsv.cpp ../../common/blas/Rtpsv_omp.cpp \
../../common/blas_cuda/iCamax.cpp ../../common/blas/iCamax_omp.cpp \
../../common/blas_cuda/iRamax.cpp ../../common/blas/iRamax_omp.cpp \
../../../reference/mplapackinit.cpp \
$(MPLAPACK_ACCEL_WITHOUT_BDSQR) Rbdsqr.cpp Cbdsqr.cpp \
../../../../mplapack/optimized/common/Rchase.h \
../../../../mplapack/optimized/common/Rqr.cpp Rqr_gpu_cuda.cu \
Rtrtri.cpp Ctrtri.cpp Rlauum.cpp Clauum.cpp Rpotri.cpp Cpotri.cpp Rgetri.cpp Cgetri.cpp Rinverse_gpu_cuda.cu \
../../../../mplapack/optimized/common/Rlaswp.cpp \
../../../../mplapack/optimized/common/Claswp.cpp \
Rsteqr.cpp Rsteqr_gpu_cuda.cu \
../../../../mplapack/optimized/sytrd/host.cpp Rsytrd_gpu_cuda.cu \
../../../../mplapack/optimized/gebrd/brd.cpp Rgebrd_gpu_cuda.cu \
../../../../mplapack/optimized/common/Rgebrd.cpp \
../../../../mplapack/optimized/common/Cgebrd.cpp \
Csteqr.cpp \
../../../../mplapack/optimized/common/Rlasr.cpp \
../../../../mplapack/optimized/common/Clasr.cpp \
../../../../mplapack/optimized/common/cuda_attempt.cpp ../../../../mplapack/optimized/common/cuda_threads.cpp Rgetrs.cpp Rpotrs.cpp Rgesv.cpp Rposv.cpp Cgetrs.cpp Cpotrs.cpp Cgesv.cpp Cposv.cpp Rsolver_gpu_cuda.cu \
Rgetrf.cpp Cgetrf.cpp Rgetrf_gpu_cuda.cu \
../../../../mplapack/optimized/common/Rgetrf2.cpp \
../../../../mplapack/optimized/common/Cgetrf2.cpp \
Rpotrf.cpp Cpotrf.cpp Rpotrf_gpu_cuda.cu \
$(MPLAPACK_DD_CUDA_LAPACK_OPTIMIZED_SOURCES) \
Rgemm.cpp Rgemm_bridge_cuda.cpp Rgemm_gpu_cuda.cu ../../common/blas_cuda/Rblas_bridge_cuda.cpp ../../common/blas_cuda/Rblas1_bridge_cuda.cpp ../../common/blas_cuda/Rtrisolve_bridge_cuda.cpp ../../common/blas_cuda/Cblas_bridge_cuda.cpp \
Rgemm_cuda.cu Rgemm_fermi.cu Rgemm_tesla.cu \
Rsyrk_legacy_cuda.cu Rsyrk_cuda.cu dd_real_cuda.h

libmplapack_dd_opt_cuda_la_LDFLAGS = $(AM_LDFLAGS) $(CUDA_LDFLAGS) -version-info $(MPLAPACK_LT_VERSION_INFO) -Wl,-rpath,$(libdir)
libmplapack_dd_opt_cuda_la_LIBADD = $(CUDA_LIBS) -lcublas -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
if IS_MACOS
libmplapack_dd_opt_cuda_la_LDFLAGS += -Wl,-flat_namespace,-undefined,dynamic_lookup
endif
if IS_MINGW
libmplapack_dd_opt_cuda_la_LDFLAGS += -fopenmp -no-undefined
endif

EXTRA_DIST = README.md \
Rgemm_fermi_NN_0.cu \
Rgemm_fermi_NN_p.cu \
Rgemm_fermi_NT_0.cu \
Rgemm_fermi_NT_p.cu \
Rgemm_fermi_TN_0.cu \
Rgemm_fermi_TN_p.cu \
Rgemm_fermi_TT_0.cu \
Rgemm_fermi_TT_p.cu \
Rgemm_tesla_NN_0.cu \
Rgemm_tesla_NN_p.cu \
Rgemm_tesla_NT_0.cu \
Rgemm_tesla_NT_p.cu \
Rgemm_tesla_TN_0.cu \
Rgemm_tesla_TN_p.cu \
Rgemm_tesla_TT_0.cu \
Rgemm_tesla_TT_p.cu \
Rsyrk_NL_0.cu \
Rsyrk_NL_p.cu \
Rsyrk_NU_0.cu \
Rsyrk_NU_p.cu \
Rsyrk_TL_0.cu \
Rsyrk_TL_p.cu \
Rsyrk_TU_0.cu \
Rsyrk_TU_p.cu

# Require non-contracting host arithmetic even if the optional probe failed.
../../../../mplapack/optimized/sytrd/libmplapack_dd_opt_cuda_la-host.lo: CXXFLAGS += -ffp-contract=off
../../../../mplapack/optimized/gebrd/libmplapack_dd_opt_cuda_la-brd.lo: CXXFLAGS += -ffp-contract=off
libmplapack_dd_opt_cuda_la_CPPFLAGS += -DMPLAPACK_SYTRD_BACKEND=1 -DMPLAPACK_GEBRD_BACKEND=1

check_PROGRAMS = solver_gpu_host_test_dd
TESTS = $(check_PROGRAMS) sytrd-quiet.sh
EXTRA_DIST += sytrd-quiet.sh
check_PROGRAMS += gebrd_gpu_device_test_dd
gebrd_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/gebrd/Rgebrd_gpu_device_test.cpp
gebrd_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS)
gebrd_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
gebrd_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
gebrd_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)
check_PROGRAMS += cgebrd_gpu_device_test_dd
cgebrd_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/gebrd/Rgebrd_gpu_device_test.cpp
cgebrd_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS) -DMPLAPACK_GEBRD_COMPLEX
cgebrd_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
cgebrd_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
cgebrd_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)
check_PROGRAMS += sytrd_gpu_device_test_dd
sytrd_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/sytrd/Rsytrd_gpu_device_test.cpp
sytrd_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS)
sytrd_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
sytrd_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
sytrd_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)

check_PROGRAMS += hetrd_gpu_device_test_dd
hetrd_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/sytrd/Rsytrd_gpu_device_test.cpp
hetrd_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS) -DMPLAPACK_SYTRD_COMPLEX
hetrd_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
hetrd_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
hetrd_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)

solver_gpu_host_test_dd_SOURCES = ../../../../mplapack/optimized/common/test/Rsolver_gpu_test.cpp
solver_gpu_host_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION
solver_gpu_host_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
solver_gpu_host_test_dd_LDADD = ../libmplapack_dd_opt.la $(QD_LIBADD) $(OPENMP_LIBS)
solver_gpu_host_test_dd_LDFLAGS = -static -Wl,--disable-new-dtags -Wl,-rpath,$(QD_LIBDIR)
check_PROGRAMS += cqr_gpu_device_test_dd
cqr_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/common/test/Rqr_gpu_device_test.cpp
cqr_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS) -DMPLAPACK_QR_COMPLEX
cqr_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
cqr_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
cqr_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)

check_PROGRAMS += inverse_gpu_host_test_dd
inverse_gpu_host_test_dd_SOURCES = ../../../../mplapack/optimized/common/test/Rinverse_gpu_test.cpp
inverse_gpu_host_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION
inverse_gpu_host_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
inverse_gpu_host_test_dd_LDADD = ../libmplapack_dd_opt.la $(QD_LIBADD) $(OPENMP_LIBS)
inverse_gpu_host_test_dd_LDFLAGS = -static $(QD_RPATH_LDFLAGS)

check_PROGRAMS += qr_gpu_device_test_dd
qr_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/common/test/Rqr_gpu_device_test.cpp
qr_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS)
qr_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
qr_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
qr_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)

check_PROGRAMS += rbdsqr_gpu_device_test_dd
rbdsqr_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/common/test/Rbdsqr_gpu_device_test.cpp
rbdsqr_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS)
rbdsqr_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
rbdsqr_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
rbdsqr_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)

check_PROGRAMS += cbdsqr_gpu_device_test_dd
cbdsqr_gpu_device_test_dd_SOURCES = ../../../../mplapack/optimized/common/test/Rbdsqr_gpu_device_test.cpp
cbdsqr_gpu_device_test_dd_CPPFLAGS = $(MPLAPACK_DD_CUDA_CPPFLAGS) $(CUDA_CFLAGS) -DMPLAPACK_BDSQR_COMPLEX
cbdsqr_gpu_device_test_dd_CXXFLAGS = $(DD_CXXFLAGS)
cbdsqr_gpu_device_test_dd_LDADD = libmplapack_dd_opt_cuda.la $(CUDA_LIBS) -lcudart $(QD_LIBADD) $(OPENMP_LIBS)
cbdsqr_gpu_device_test_dd_LDFLAGS = $(CUDA_LDFLAGS) $(QD_RPATH_LDFLAGS)

TESTS_ENVIRONMENT = OMP_NUM_THREADS=1

clean-local:
	rm -f *.lo.d
