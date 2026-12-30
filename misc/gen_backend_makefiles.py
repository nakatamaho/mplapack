#!/usr/bin/env python3
"""Generate the per-backend Makefile.am files from backends.txt.

For every backend in backends.txt this writes

    mpblas/optimized/<name>/Makefile.am
    mpblas/test/<name>/Makefile.am
    mplapack/test/compare/<name>/Makefile.am
    benchmark/Makefile.<name>.am

from the templates in misc/backend_makefiles/.  Flags follow the backend's
build traits (backends.txt); settings that do not follow from the traits are
in misc/backend_makefiles/backends.conf.

    misc/gen_backend_makefiles.py          write the files
    misc/gen_backend_makefiles.py --check  exit 1 if any file is out of date

Template syntax: %%b%% and %%B%% are the backend name in lower and upper
case, %%key%% is a value, and a line holding only "%%block key%%" is replaced
by zero or more lines.
"""

import argparse
import configparser
import pathlib
import re
import sys

TOP = pathlib.Path(__file__).resolve().parent.parent
TEMPLATE_DIR = TOP / "misc" / "backend_makefiles"

OUTPUTS = [
    ("mpblas_optimized", "mpblas/optimized/{b}/Makefile.am"),
    ("mpblas_test", "mpblas/test/{b}/Makefile.am"),
    ("compare", "mplapack/test/compare/{b}/Makefile.am"),
    ("benchmark", "benchmark/Makefile.{b}.am"),
]

CONF_KEYS = {
    "accelerator", "smoke_check_only", "smoke_extra", "compare_tolerance",
    "compare_rlamch_per_abi", "compare_test_env", "bench_quadmath_conditional",
    "bench_note", "opt_nofma", "rgemm_opt", "rgemm_gpu_host_test", "qd_ops_test",
    "freal",
}

# Sources of mpblas/optimized/common/blas_cuda (the dd/td/qd CUDA BLAS).
BLAS_CUDA_SOURCES = ["Rblas_bridge_cuda", "Rblas1_bridge_cuda", "Rsyrk", "Rsyr2k", "Rsymm", "Rtrmm", "Rtrsm", "Rgemv",
                     "Rsymv", "Rtrmv", "Rger", "Rsyr", "Rsyr2", "Rscal", "Rswap", "Rrot"]
CBLAS_CUDA_SOURCES = ["Cblas_bridge_cuda", "Cgemm", "Csymm", "Chemm", "Ctrmm", "Ctrsm", "Cgemv", "Cgeru",
                      "Cgerc", "Caxpy", "Ccopy", "Cswap", "CRrot", "Cscal", "CRscal", "Csyrk", "Cherk",
                      "Csyr2k", "Cher2k", "Cgemmtr", "Rgemmtr", "Cher", "Cher2",
                      "Chemv", "Chbmv", "Rsbmv", "Chpmv", "Rspmv", "Rgbmv", "Cgbmv", "Ctrmv", "Rtbmv", "Ctbmv", "Rtpmv", "Ctpmv", "Rspr", "Rspr2", "Chpr", "Chpr2"]

# The MPFR backend is the test oracle; every other backend's tests link it.
ORACLE = "mpfr"


def read_backends():
    backends = []
    for line in (TOP / "backends.txt").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        name, real, complex_, default, traits = line.split()
        traits = [] if traits == "-" else traits.split(",")
        backends.append((name, traits))
    return backends


def read_conf(names):
    conf = configparser.ConfigParser(interpolation=None)
    conf.read(TEMPLATE_DIR / "backends.conf")
    for section in conf.sections():
        if section not in names:
            sys.exit(f"backends.conf: [{section}] is not in backends.txt")
        unknown = set(conf[section]) - CONF_KEYS
        if unknown:
            sys.exit(f"backends.conf: [{section}]: unknown keys {sorted(unknown)}")
    return conf


def values(name, traits, conf):
    """Template values for one backend."""
    c = conf[name] if conf.has_section(name) else {}
    qd = "qd" in traits
    nofma = "nofma" in traits
    gmp = "gmp" in traits
    mpfr = "mpfr" in traits
    v = {}

    # mpblas/optimized
    if gmp:
        v["opt_cppflags"] = ("$(GMPFRXX_MKII_CPPFLAGS) -I$(top_srcdir)/include $(OPENMP_CXXFLAGS) "
                             "-I$(GMP_INCLUDEDIR) -DMPLAPACK_BUILD_WITH_%%B%%  -finline-functions")
        v["opt_libadd"] = "$(GMP_LIBS) $(OPENMP_LIBS)"
    elif mpfr:
        v["opt_cppflags"] = ("$(GMPFRXX_MKII_CPPFLAGS) -I$(top_srcdir)/include -I$(GMP_INCLUDEDIR) "
                             "-I$(MPFR_INCLUDEDIR) -I$(MPC_INCLUDEDIR) $(OPENMP_CXXFLAGS) "
                             "-DMPLAPACK_BUILD_WITH_%%B%%")
        v["opt_libadd"] = "$(MPLAPACK_MPFR_LIBS) $(OPENMP_LIBS)"
    else:
        v["opt_cppflags"] = ("-I. -I$(top_srcdir)/include -I$(QD_INCLUDEDIR) $(OPENMP_CXXFLAGS) "
                             "-DMPLAPACK_BUILD_WITH_%%B%%")
        v["opt_libadd"] = ("$(QD_LIBADD) " if qd else "") + "$(OPENMP_LIBS)"
    # __float128 math functions come from libquadmath on some platforms.
    v["opt_quadmath"] = ["if BINARY128_USE_QUADMATH",
                         "libmplapack_%%b%%_opt_la_LIBADD += $(QUADMATH_LDFLAGS) -lquadmath",
                         "endif"] if name == "binary128" else []
    if nofma:
        v["opt_cxxflags"] = ["libmplapack_%%b%%_opt_la_CXXFLAGS = $(DD_CXXFLAGS)"]
    elif c.get("opt_nofma", "no") == "yes":
        v["opt_cxxflags"] = ["# The blocked Rgemm needs uncontracted arithmetic.",
                             "libmplapack_%%b%%_opt_la_CXXFLAGS = $(DD_CXXFLAGS)"]
    else:
        v["opt_cxxflags"] = []
    # Optimized Rgemm tests of mpblas/optimized/common
    # and its tests (test/*.cpp include ../../common/test/*.cpp).
    rgemm_opt = c.get("rgemm_opt", "no") == "yes"
    gpu_host = c.get("rgemm_gpu_host_test", "no") == "yes"
    # (the blocked Rgemm itself, ../common/blas/Rgemm_blocked_omp.cpp, is in
    # every optimized library)
    v["opt_rgemm_sources"] = ""
    freal = c.get("freal", "no") == "yes"
    v["opt_lapack_sources"] = "$(MPLAPACK_OPT_REFERENCE_SOURCES)"
    if freal:
        v["opt_lapack_sources"] = ("$(MPLAPACK_OPT_WITHOUT_BDSQR) "
            "../../../mplapack/optimized/mpfr/Rbdsqr.cpp ../../../mplapack/optimized/mpfr/Cbdsqr.cpp "
            "../../../mplapack/optimized/mpfr/bdsqr_dispatch.h openmp/bdsqr_cpu.h openmp/bdsqr_iteration.h")
    if freal:
        v["opt_rgemm_sources"] = " openmp/Rgemm_freal_omp.cpp openmp/Rgemm_freal_x86.cpp openmp/Rgemm_freal_generic.cpp \\\nopenmp/Rfreal_blas.cpp openmp/Rfreal_blas_128.cpp openmp/Rfreal_blas_192.cpp openmp/Rfreal_blas_256.cpp openmp/Rfreal_blas_320.cpp openmp/Rfreal_blas_384.cpp openmp/Rfreal_blas_448.cpp openmp/Rfreal_blas_512.cpp openmp/Rfreal_blas_576.cpp openmp/Rfreal_blas_640.cpp openmp/Rfreal_blas_704.cpp openmp/Rfreal_blas_768.cpp openmp/Rfreal_blas_832.cpp openmp/Rfreal_blas_896.cpp openmp/Rfreal_blas_960.cpp openmp/Rfreal_blas_1024.cpp openmp/Rfreal_blas_1536.cpp openmp/Rfreal_blas_2048.cpp"
    # Program names carry the backend: their objects of ../common/test/*.cpp
    # are built in that shared directory.
    programs = ["Rblas1_fast_test_%%b%%", "Rblas_omp_test_%%b%%", "Cblas_omp_test_%%b%%", "Rlapack_omp_test_%%b%%", "Rgemm_winograd_omp_test_%%b%%"]
    tests = ["",
             "# Parallel Level 1/2/3 BLAS (../common/blas), real and complex:",
             "# bit-identical to the reference routines.",
             "Rblas_omp_test_%%b%%_SOURCES = ../common/test/Rblas_omp_test.cpp",
             "Rblas_omp_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
             "Rblas_omp_test_%%b%%_LDFLAGS = -static" + (" $(QD_RPATH_LDFLAGS)" if qd else ""),
             "Rblas_omp_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)",
             "Cblas_omp_test_%%b%%_SOURCES = ../common/test/Cblas_omp_test.cpp",
             "Cblas_omp_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
             "Cblas_omp_test_%%b%%_LDFLAGS = -static" + (" $(QD_RPATH_LDFLAGS)" if qd else ""),
             "Cblas_omp_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)",
             "# Rgetrf, Rpotrf, Cgetrf, Cpotrf with look-ahead (mplapack/optimized/common):",
             "# bit-identical to the reference routines.",
             "Rlapack_omp_test_%%b%%_SOURCES = ../common/test/Rlapack_omp_test.cpp",
             "Rlapack_omp_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
             "Rlapack_omp_test_%%b%%_LDFLAGS = -static" + (" $(QD_RPATH_LDFLAGS)" if qd else ""),
             "Rlapack_omp_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)",
             "Rgemm_winograd_omp_test_%%b%%_SOURCES = ../common/test/Rgemm_winograd_omp_test.cpp",
             "Rgemm_winograd_omp_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
             "Rgemm_winograd_omp_test_%%b%%_LDFLAGS = -static" + (" $(QD_RPATH_LDFLAGS)" if qd else ""),
             "Rgemm_winograd_omp_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
    if name == "double":
        programs.append("Rblas_triangle_test_double")
        tests += ["Rblas_triangle_test_double_SOURCES = ../common/test/Rblas_triangle_test.cpp",
                  "Rblas_triangle_test_double_CPPFLAGS = $(libmplapack_double_opt_la_CPPFLAGS)",
                  "Rblas_triangle_test_double_LDFLAGS = -static",
                  "Rblas_triangle_test_double_LDADD = libmplapack_double_opt.la $(libmplapack_double_opt_la_LIBADD)"]
    if freal:
        programs += ["Rgemm_freal_test", "Rfreal_blas_test"]
        for bd in ("bdsqr_cpu_test", "bdsqr_cpu_limit"):
            programs.append(bd)
            tests += [bd + "_SOURCES = test/bdsqr_cpu_test.cpp",
                      bd + "_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
                      bd + "_LDFLAGS = -static",
                      bd + "_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
        tests += ["bdsqr_cpu_limit_SOURCES += openmp/Rfreal_blas_512.cpp",
                  "bdsqr_cpu_limit_CPPFLAGS += -DBDSQR_TEST_LIMIT"]
        tests += ["# The fixed-precision Rgemm kernels (openmp/Rgemm_freal_*.cpp) against",
                  "# openmp/Rgemm_*_omp.cpp, bit for bit.",
                  "Rgemm_freal_test_SOURCES = test/Rgemm_freal_test.cpp",
                  "Rgemm_freal_test_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
                  "Rgemm_freal_test_LDFLAGS = -static",
                  "Rgemm_freal_test_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)",
                  "# The fixed-precision BLAS (openmp/Rfreal_blas*.cpp) against the reference",
                  "# code, bit for bit, for every routine.",
                  "Rfreal_blas_test_SOURCES = test/Rfreal_blas_test.cpp",
                  "Rfreal_blas_test_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
                  "Rfreal_blas_test_LDFLAGS = -static",
                  "Rfreal_blas_test_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
    if c.get("qd_ops_test", "no") == "yes":
        programs.append("Rqd_ops_test")
        tests += ["# The dd/td/qd arithmetic of the SIMD and GPU kernels against libQD3's",
                  "# (branch-free) operators, bit for bit.",
                  "Rqd_ops_test_SOURCES = ../common/test/Rqd_ops_test.cpp",
                  "Rqd_ops_test_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
                  "Rqd_ops_test_CXXFLAGS = $(DD_CXXFLAGS)",
                  "Rqd_ops_test_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                  "Rqd_ops_test_LDADD = $(QD_LIBADD)"]
    if rgemm_opt:
        programs.append("Rgemm_opt_test")
        tests += ["# Optimized Rgemm (../common/Rgemm_*_common.h): the blocked engine is",
                  "# bit-identical to openmp/Rgemm_*_omp.cpp; Winograd and Ozaki are bounded.",
                  "Rgemm_opt_test_SOURCES = test/Rgemm_opt_test.cpp",
                  "Rgemm_opt_test_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DRGEMM_TEST_%%B%%",
                  "Rgemm_opt_test_CXXFLAGS = $(DD_CXXFLAGS)",
                  "Rgemm_opt_test_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                  "Rgemm_opt_test_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
        if gpu_host:
            programs.append("Rgemm_gpu_host_test")
            programs.append("Rblas_gpu_host_test_%%b%%")
            programs.append("Rtrisolve_gpu_host_test_%%b%%")
            tests += ["Rtrisolve_gpu_host_test_%%b%%_SOURCES = ../common/test/Rtrisolve_gpu_test.cpp ../common/blas_cuda/Rtrisolve_bridge_cuda.cpp " + " ".join(
                          "../common/blas_cuda/%s.cpp" % r for r in "Rtrsv Rtbsv Rtpsv Ctrsv Ctbsv Ctpsv".split()),
                      "Rtrisolve_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rtrisolve_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rtrisolve_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rtrisolve_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            programs.append("Rtrisolve_wave_order_host_test_%%b%%")
            tests += ["Rtrisolve_wave_order_host_test_%%b%%_SOURCES = ../common/test/Rtrisolve_wave_order_test.cpp ../common/blas_cuda/Rtrisolve_bridge_cuda.cpp " + " ".join(
                          "../common/blas_cuda/%s.cpp" % r for r in "Rtrsv Rtbsv Rtpsv Ctrsv Ctbsv Ctpsv".split()),
                      "Rtrisolve_wave_order_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rtrisolve_wave_order_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rtrisolve_wave_order_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rtrisolve_wave_order_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            programs.append("Rblas1_gpu_host_test_%%b%%")
            tests += ["Rblas1_gpu_host_test_%%b%%_SOURCES = ../common/test/Rblas1_gpu_test.cpp ../common/blas_cuda/Rblas_bridge_cuda.cpp ../common/blas_cuda/Rblas1_bridge_cuda.cpp " + " ".join(
                          "../common/blas_cuda/%s.cpp" % r for r in "Raxpy Rcopy Rdot Cdotc Cdotu Rasum RCasum Rnrm2 RCnrm2 iRamax iCamax".split()),
                      "Rblas1_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rblas1_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rblas1_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rblas1_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            programs.append("Cblas_gpu_host_test_%%b%%")
            programs.append("Rlapack_gpu_host_test_%%b%%")
            programs.append("Rpotrf_gpu_host_test_%%b%%")
            programs.append("Rgetrf_gpu_host_test_%%b%%")
            tests += ["",
                      "Rgetrf_gpu_host_test_%%b%%_SOURCES = ../../../mplapack/optimized/common/test/Rgetrf_gpu_test.cpp",
                      "Rgetrf_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rgetrf_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rgetrf_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rgetrf_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            tests += ["",
                      "Rpotrf_gpu_host_test_%%b%%_SOURCES = ../../../mplapack/optimized/common/test/Rpotrf_gpu_test.cpp",
                      "Rpotrf_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rpotrf_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rpotrf_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rpotrf_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            tests += ["",
                      "Rlapack_gpu_host_test_%%b%%_SOURCES = ../common/test/Rlapack_gpu_test.cpp",
                      "Rlapack_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rlapack_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rlapack_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rlapack_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            tests += ["# The CUDA complex Level 1/2/3 BLAS code run on the host (no CUDA needed).",
                      "Cblas_gpu_host_test_%%b%%_SOURCES = ../common/test/Cblas_gpu_test.cpp " + " ".join(
                          "../common/blas_cuda/%s.cpp" % r for r in CBLAS_CUDA_SOURCES),
                      "Cblas_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Cblas_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Cblas_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Cblas_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
            tests += ["# The CUDA Level 1/2/3 BLAS code run on the host (no CUDA needed).",
                      "Rblas_gpu_host_test_%%b%%_SOURCES = ../common/test/Rblas_gpu_test.cpp " + " ".join(
                          "../common/blas_cuda/%s.cpp" % r for r in BLAS_CUDA_SOURCES),
                      "Rblas_gpu_host_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rblas_gpu_host_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rblas_gpu_host_test_%%b%%_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rblas_gpu_host_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)",
                      "# The CUDA Rgemm code run on the host (no CUDA needed).",
                      "Rgemm_gpu_host_test_SOURCES = test/Rgemm_gpu_host_test.cpp cuda/Rgemm_bridge_cuda.cpp",
                      "Rgemm_gpu_host_test_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS) -DRGEMM_TEST_%%B%% -DMPLAPACK_GEMM_CUDA_HOST_EMULATION",
                      "Rgemm_gpu_host_test_CXXFLAGS = $(DD_CXXFLAGS)",
                      "Rgemm_gpu_host_test_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                      "Rgemm_gpu_host_test_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
    tests += ["Rblas1_fast_test_%%b%%_SOURCES = ../common/test/Rblas1_fast_test.cpp",
              "Rblas1_fast_test_%%b%%_CPPFLAGS = $(libmplapack_%%b%%_opt_la_CPPFLAGS)",
              "Rblas1_fast_test_%%b%%_CXXFLAGS = $(DD_CXXFLAGS)",
              "Rblas1_fast_test_%%b%%_LDFLAGS = -static" + (" $(QD_RPATH_LDFLAGS)" if qd else ""),
              "Rblas1_fast_test_%%b%%_LDADD = libmplapack_%%b%%_opt.la $(libmplapack_%%b%%_opt_la_LIBADD)"]
    runners = programs.copy()
    if name == "mpfr":
        runners.append("check-bdsqr-disabled.sh")
        tests.append("dist_check_SCRIPTS = check-bdsqr-disabled.sh")
    if name == "dd":
        # Only the library should see the hook, not the included scalar oracle.
        v["opt_cxxflags"].append("libmplapack_dd_opt_la_CXXFLAGS += -DMPLAPACK_USE_RCHASE")
        programs.append("Rchase_test_dd")
        runners.append("check-Rchase.sh")
        tests += ["", "dist_check_SCRIPTS = check-Rchase.sh",
                  "Rchase_test_dd_SOURCES = ../../../mplapack/optimized/common/test/Rchase_test.cpp ../../../mplapack/optimized/common/Rchase.h",
                  "Rchase_test_dd_CPPFLAGS = $(libmplapack_dd_opt_la_CPPFLAGS)",
                  "Rchase_test_dd_CXXFLAGS = $(DD_CXXFLAGS)",
                  "Rchase_test_dd_LDFLAGS = -static $(QD_RPATH_LDFLAGS)",
                  "Rchase_test_dd_LDADD = libmplapack_dd_opt.la $(libmplapack_dd_opt_la_LIBADD)"]
    tests.insert(3, "check_PROGRAMS = " + " ".join(programs))
    tests.append("TESTS = " + " ".join(runners))
    v["opt_rgemm_tests"] = tests
    v["opt_mingw_ldflags"] = " -lquadmath" if "binary128libs" in traits else ""
    accelerator = c.get("accelerator", "")
    if accelerator:
        subdir, conditional = accelerator.split()
        v["opt_accelerator"] = ["SUBDIRS =", f"if {conditional}", f"SUBDIRS += {subdir}", "endif", ""]
    else:
        v["opt_accelerator"] = []

    # mpblas/test and mplapack/test/compare link the MPFR oracle as well.
    if name == ORACLE:
        v["oracle_archive"] = v["oracle_lib"] = v["oracle_opt_lib"] = ""
    else:
        v["oracle_archive"] = ",$(top_builddir)/mplapack/reference/.libs/libmplapack_mpfr.a"
        v["oracle_lib"] = " -lmplapack_mpfr"
        v["oracle_opt_lib"] = " -L$(top_builddir)/mplapack/reference -lmplapack_mpfr"

    # mpblas/test
    smoke = "arithmetic.test_%%b%% complex.test_%%b%%"
    if c.get("smoke_extra", ""):
        smoke += " " + c["smoke_extra"]
    if c.get("smoke_check_only", "no") == "yes":
        v["test_check_programs"] = [
            f"mpblas_%%b%%_smoke_programs = {smoke}",
            "check_PROGRAMS = $(mpblas_%%b%%_smoke_programs)",
            "mpblas_%%b%%_smoke_TESTS = $(mpblas_%%b%%_smoke_programs)",
        ]
    else:
        v["test_check_programs"] = [
            "check_PROGRAMS = $(mpblas_%%b%%_test_PROGRAMS)",
            f"mpblas_%%b%%_smoke_TESTS = {smoke}",
        ]
    if qd:
        v["test_mplibs"] = ("-L$(MPC_LIBDIR) -L$(MPFR_LIBDIR) -L$(GMP_LIBDIR) -lmpc -lmpfr -lgmp "
                            "-L$(QD_LIBDIR) -lqd $(QD_RPATH_LDFLAGS)")
    else:
        v["test_mplibs"] = "-L$(MPC_LIBDIR) -L$(MPFR_LIBDIR) -L$(GMP_LIBDIR) -lmpfr -lmpc -lgmp"
    v["test_cxxflags"] = (
        "$(GMPFRXX_MKII_CPPFLAGS) $(OPENMP_CXXFLAGS) -I$(top_srcdir)/include -I$(GMP_INCLUDEDIR) "
        "-I$(MPFR_INCLUDEDIR) -I$(MPC_INCLUDEDIR)"
        + (" -I$(QD_INCLUDEDIR)" if qd else "")
        + " -DMPLAPACK_BUILD_WITH_%%B%% -DMPLAPACK_INTERNAL"
        + (" $(DD_CXXFLAGS)" if nofma else ""))

    # mplapack/test/compare
    v["compare_lartg_limits"] = [] if mpfr or gmp else [
        "",
        "compare_tests += LartgLimits.test_%%b%%",
        "TESTS += LartgLimits.test_%%b%%",
        "LartgLimits_test_%%b%%_SOURCES = ../common/LartgLimits.cpp",
        "LartgLimits_test_%%b%%_CXXFLAGS = $(test_cxxflags) -pthread",
    ]
    env = c.get("compare_test_env", "").split()
    if env:
        v["compare_env"] = (
            [f"%%B%%_COMPARE_TEST_ENV = {' '.join(env)}", "backend_tests_environment = \\"]
            + [f"    {a}; export {a.split('=')[0]};" + (" \\" if i < len(env) - 1 else "")
               for i, a in enumerate(env)]
            + [""])
        env_prefix = "$(%%B%%_COMPARE_TEST_ENV) "
    else:
        v["compare_env"] = []
        env_prefix = ""
    tolerance = c.get("compare_tolerance", "")
    per_abi = c.get("compare_rlamch_per_abi", "no") == "yes"
    scripts = []
    for routine in ("Rlaruv", "Rlamch"):
        reference = f"{routine}_reference.txt"
        label = routine
        if routine == "Rlamch" and per_abi:
            reference = "Rlamch_reference@ABI_BITS@.txt"
            label = "Rlamch (@ABI_BITS@-bit)"
        scripts += [f"run_{routine}_test.sh: Makefile", "\t@echo '#!/bin/sh' > $@"]
        if tolerance:
            scripts.append("\t@echo 'NUM_DIFF_PY=\"$(top_srcdir)/misc/num_diff.py\"' >> $@")
        scripts.append(f"\t@echo '{env_prefix}$${{LOG_COMPILER}} ./{routine}.test_%%b%%$${{EXEEXT}} || true' >> $@")
        if tolerance:
            scripts.append(f"\t@echo 'if python3 \"$${{NUM_DIFF_PY}}\" \"$${{srcdir}}/{reference}\" "
                           f"{routine}.txt --tol {tolerance}; then' >> $@")
        else:
            scripts.append(f"\t@echo 'if diff -u $${{srcdir}}/{reference} {routine}.txt > /dev/null 2>&1; then' >> $@")
        scripts += [f"\t@echo '  echo \"PASS: {label}\"; exit 0' >> $@", "\t@echo 'else' >> $@"]
        if tolerance:
            scripts.append(f"\t@echo '  echo \"FAIL: {label}\"; exit 1' >> $@")
        else:
            scripts.append(f"\t@echo '  echo \"FAIL: {label}\"; diff $${{srcdir}}/{reference} {routine}.txt; exit 1' >> $@")
        scripts += ["\t@echo 'fi' >> $@", "\t@chmod +x $@", ""]
    if per_abi:
        scripts.append("EXTRA_DIST = Rlamch_reference32.txt Rlamch_reference64.txt Rlaruv_reference.txt")
    else:
        scripts.append("EXTRA_DIST = Rlaruv_reference.txt Rlamch_reference.txt")
    v["compare_run_scripts"] = scripts
    v["qd_include"] = " -I$(QD_INCLUDEDIR)" if qd else ""
    v["nofma_cxxflags"] = "$(DD_CXXFLAGS)" if nofma else ""
    v["compare_whole_archive_libs"] = "-lquadmath" if "binary128libs" in traits else ""
    v["compare_rpath"] = ["backend_rpath_ldflags = $(QD_RPATH_LDFLAGS)"] if qd else []
    if qd:
        v["compare_mplibs"] = "-L$(MPC_LIBDIR) -L$(MPFR_LIBDIR) -L$(QD_LIBDIR) -lmpc -lmpfr -lgmp -lqd"
    elif mpfr:
        v["compare_mplibs"] = "-L$(MPC_LIBDIR) -L$(MPFR_LIBDIR) -L$(GMP_LIBDIR) -lmpc -lmpfr -lgmp"
    else:
        v["compare_mplibs"] = "-L$(MPC_LIBDIR) -L$(MPFR_LIBDIR) -lmpc -lmpfr -lgmp"

    # benchmark
    if gmp:
        v["bench_cxxflags"] = ("$(GMPFRXX_MKII_CPPFLAGS) $(OPENMP_CXXFLAGS) -I$(top_srcdir)/include "
                               "-I$(GMP_INCLUDEDIR) -I$(MPC_INCLUDEDIR) -DMPLAPACK_BUILD_WITH_%%B%%")
        libs = "-L$(GMP_LIBDIR) -lgmp "
    elif mpfr:
        v["bench_cxxflags"] = ("$(GMPFRXX_MKII_CPPFLAGS) $(OPENMP_CXXFLAGS) -I$(top_srcdir)/include "
                               "-I$(GMP_INCLUDEDIR) -I$(MPFR_INCLUDEDIR) -I$(MPC_INCLUDEDIR) "
                               "-DMPLAPACK_BUILD_WITH_%%B%%")
        libs = "-L$(MPC_LIBDIR) -L$(MPFR_LIBDIR) -L$(GMP_LIBDIR) -lmpfr -lmpc -lgmp "
    else:
        v["bench_cxxflags"] = ("$(OPENMP_CXXFLAGS) -I$(top_srcdir)/include"
                               + (" -I$(QD_INCLUDEDIR)" if qd else "")
                               + " -DMPLAPACK_BUILD_WITH_%%B%%"
                               + (" $(DD_CXXFLAGS)" if nofma else ""))
        libs = "-L$(QD_LIBDIR) -lqd " if qd else ""
    quadmath = c.get("bench_quadmath_conditional", "")
    if not quadmath and "binary128libs" in traits:
        quadmath = "BINARY128_USE_QUADMATH"

    def libdepends(extra):
        return [f"%%b%%_libdepends    = $(%%b%%lapack_libdepends) {extra}$(DYLD)",
                f"%%b%%opt_libdepends = -L$(top_builddir)/mpblas/optimized/%%b%% -lmplapack_%%b%%_opt {extra}$(DYLD)"]

    if quadmath:
        v["bench_libdepends"] = (["", f"if {quadmath}"] + libdepends(libs + "-lquadmath ")
                                 + ["else"] + libdepends(libs) + ["endif"])
    else:
        v["bench_libdepends"] = libdepends(libs)
    note = c.get("bench_note", "").strip()
    v["bench_note"] = ([f"# {line}" for line in note.splitlines()] + [""]) if note else []
    return v


def render(template_name, name, v):
    text = (TEMPLATE_DIR / f"{template_name}.am.in").read_text()
    out = []
    for line in text.split("\n"):
        m = re.fullmatch(r"%%block (\w+)%%", line)
        if m:
            out.extend(v[m.group(1)])
        else:
            out.append(line)
    text = "\n".join(out)
    text = text.replace("%%template%%", f"{template_name}.am.in")

    def scalar(m):
        key = m.group(1)
        if key == "b":
            return name
        if key == "B":
            return name.upper()
        value = v[key]
        assert isinstance(value, str), key
        return value

    # Values may themselves contain %%b%% and %%B%%.
    for _ in range(2):
        text = re.sub(r"%%(\w+)%%", scalar, text)
    if "%%" in text:
        sys.exit(f"{template_name}.am.in: unresolved placeholder for {name}")
    return "\n".join(line.rstrip() for line in text.split("\n"))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="report out-of-date files instead of writing them")
    args = parser.parse_args()

    backends = read_backends()
    conf = read_conf({name for name, _ in backends})
    stale = []
    for name, traits in backends:
        v = values(name, traits, conf)
        for template_name, pattern in OUTPUTS:
            path = TOP / pattern.format(b=name)
            text = render(template_name, name, v)
            if path.exists() and path.read_text() == text:
                continue
            if args.check:
                stale.append(path.relative_to(TOP))
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text)
                print(f"wrote {path.relative_to(TOP)}")
    if stale:
        print("out of date (run misc/gen_backend_makefiles.py):", file=sys.stderr)
        for path in stale:
            print(f"  {path}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
