cmake_minimum_required(VERSION 3.20)

# -----------------------------------------------------------------------------
# MPLAPACK — multiple-precision BLAS and LAPACK in C++.
#
# This is a modern CMake build that produces, for each enabled precision
# backend, one self-contained library (mplapack_<backend>) with
# namespaced targets and an installed package config, so that downstream
# projects can consume MPLAPACK either via find_package(mplapack) or via
# FetchContent.  Precision dependencies (GMP/MPFR/MPC/QD) are located with
# find_package; they are NOT downloaded or built here.
# -----------------------------------------------------------------------------

# Keep version in sync with configure.ac (m4 MPLAPACK_VER_* and LAPACK_VER_*).
project(mplapack
  VERSION 3.0.1
  DESCRIPTION "A multiple precision version of BLAS and LAPACK"
  HOMEPAGE_URL "https://github.com/nakatamaho/mplapack"
  LANGUAGES CXX C)

set(MPLAPACK_LAPACK_VERSION "3.12.1")

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(GNUInstallDirs)
include(CMakeDependentOption)
include(CheckCXXCompilerFlag)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Build everything (libraries, tests, examples, benchmarks) with a fixed C++
# standard.  The default remains gnu++17.  Callers can select the standard with
# -DMPLAPACK_CXX_STANDARD=20/23 or -DCMAKE_CXX_STANDARD=20/23, and can select
# strict ISO mode with -DMPLAPACK_CXX_EXTENSIONS=OFF or -DCMAKE_CXX_EXTENSIONS=OFF.
# Consumers still inherit only the C++17 floor exported as a PUBLIC compile
# feature on the backend targets.
if(DEFINED CMAKE_CXX_STANDARD AND NOT CMAKE_CXX_STANDARD STREQUAL "")
  set(_mplapack_default_cxx_standard "${CMAKE_CXX_STANDARD}")
else()
  set(_mplapack_default_cxx_standard 17)
endif()
if(DEFINED CMAKE_CXX_EXTENSIONS AND NOT CMAKE_CXX_EXTENSIONS STREQUAL "")
  set(_mplapack_default_cxx_extensions "${CMAKE_CXX_EXTENSIONS}")
else()
  set(_mplapack_default_cxx_extensions ON)
endif()
set(MPLAPACK_CXX_STANDARD "${_mplapack_default_cxx_standard}" CACHE STRING
    "C++ standard used to build MPLAPACK (17, 20, or 23)")
set_property(CACHE MPLAPACK_CXX_STANDARD PROPERTY STRINGS 17 20 23)
option(MPLAPACK_CXX_EXTENSIONS
       "Build MPLAPACK with compiler C++ extensions enabled (gnu++ mode)"
       ${_mplapack_default_cxx_extensions})
if(NOT MPLAPACK_CXX_STANDARD MATCHES "^(17|20|23)$")
  message(FATAL_ERROR "MPLAPACK_CXX_STANDARD must be 17, 20, or 23")
endif()
set(CMAKE_CXX_STANDARD ${MPLAPACK_CXX_STANDARD})
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ${MPLAPACK_CXX_EXTENSIONS})

# Intel compilers default to a value-unsafe floating-point model (fp-model
# fast: reassociation, contraction), which breaks double-double and the
# other expansion types.  As configure.ac does for CFLAGS/CXXFLAGS, build
# every translation unit with the strict model.
if(CMAKE_CXX_COMPILER_ID MATCHES "^Intel")
  add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-fp-model=strict>")
endif()
if(CMAKE_C_COMPILER_ID MATCHES "^Intel")
  add_compile_options("$<$<COMPILE_LANGUAGE:C>:-fp-model=strict>")
endif()
set(MPLAPACK_CHECK_UNIQUE_SYMBOLS_ENV
    "${CMAKE_COMMAND}" "-E" "env"
    "CXX=${CMAKE_CXX_COMPILER}"
    "NM=${CMAKE_NM}"
    "OBJDUMP=${CMAKE_OBJDUMP}")

# ABI (libtool -version-info 3:0:0) — independent of the package version.
set(MPLAPACK_LIB_VERSION   "3.0.1")
set(MPLAPACK_LIB_SOVERSION "3")

# -----------------------------------------------------------------------------
# Options
# -----------------------------------------------------------------------------
# One MPLAPACK_ENABLE_<NAME> option per row of backends.txt.
include(MplapackBackendTable)
foreach(_b IN LISTS MPLAPACK_BACKENDS)
  string(TOUPPER "${_b}" _B)
  option(MPLAPACK_ENABLE_${_B} "Build the ${_b} backend"
    ${MPLAPACK_BACKEND_${_b}_DEFAULT})
endforeach()
option(MPLAPACK_ENABLE_OPT       "Build optimized libraries"                ON)
option(MPLAPACK_ENABLE_CUDA      "Build the DD CUDA accelerator library"    OFF)
option(MPLAPACK_ENABLE_MPFR_CUDA "Build the MPFR CUDA accelerator library (Rgemm on the GPU)" OFF)
option(MPLAPACK_MPFR_CUDA_RT_LARGE "MPFR CUDA: also the 8192/16384-bit runtime-precision complex BLAS (long device compilation)" OFF)
option(MPLAPACK_ENABLE_QD_CUDA   "Build the QD CUDA accelerator library (Rgemm on the GPU)" OFF)
option(MPLAPACK_ENABLE_TD_CUDA   "Build the TD CUDA accelerator library (Rgemm on the GPU)" OFF)
set(MPLAPACK_MPC_CUDA_INCLUDE_DIR "" CACHE PATH
    "Include directory of an installed mpc_cuda (contains mpc_cuda.cuh); empty: build external/mpc_cuda")
set(MPLAPACK_MPC_CUDA_LIBRARY "" CACHE FILEPATH
    "libmpc_cuda.a of an installed mpc_cuda (default: <include dir>/../lib/libmpc_cuda.a)")
option(MPLAPACK_ENABLE_OPENCL    "Build the binary128 OpenCL library"       OFF)
option(MPLAPACK_ENABLE_GMPFRXX_MKII "Use bundled gmpfrxx_mkII for GMP/MPFR backends" ON)
set(MPLAPACK_CUDA_ARCHITECTURES "70;80;90" CACHE STRING
    "CUDA architectures for mplapack_dd_opt_cuda")

option(MPLAPACK_BUILD_EXAMPLES   "Build the examples"                      OFF)
option(MPLAPACK_BUILD_TESTS      "Build the test suite"                    OFF)
option(MPLAPACK_BUILD_BENCHMARKS "Build the benchmarks (needs OpenBLAS)"   OFF)

set(MPLAPACK_INTEGER_BITS "auto" CACHE STRING
    "Bit width for mplapackint (auto, 32, or 64)")
set_property(CACHE MPLAPACK_INTEGER_BITS PROPERTY STRINGS auto 32 64)
if(MPLAPACK_INTEGER_BITS STREQUAL "auto")
  if(CMAKE_SIZEOF_VOID_P EQUAL 8)
    set(MPLAPACK_INTEGER_BITS_CONFIG 64)
  else()
    set(MPLAPACK_INTEGER_BITS_CONFIG 32)
  endif()
elseif(MPLAPACK_INTEGER_BITS STREQUAL "32")
  set(MPLAPACK_INTEGER_BITS_CONFIG 32)
elseif(MPLAPACK_INTEGER_BITS STREQUAL "64")
  set(MPLAPACK_INTEGER_BITS_CONFIG 64)
else()
  message(FATAL_ERROR "MPLAPACK_INTEGER_BITS must be auto, 32, or 64")
endif()
if(MPLAPACK_INTEGER_BITS_CONFIG EQUAL 64)
  set(MPLAPACK_INTEGER_TYPE int64_t)
else()
  set(MPLAPACK_INTEGER_TYPE int32_t)
endif()

# -----------------------------------------------------------------------------
# Dependencies and bundled gmpfrxx_mkII header extraction
# -----------------------------------------------------------------------------
# Dependencies follow the traits of the enabled backends (backends.txt).
mplapack_enabled_backend_traits(_mplapack_enabled_traits)
foreach(_trait gmp mpfr qd)
  string(TOUPPER "${_trait}" _TRAIT)
  if(_trait IN_LIST _mplapack_enabled_traits)
    set(MPLAPACK_USES_${_TRAIT} ON)
  else()
    set(MPLAPACK_USES_${_TRAIT} OFF)
  endif()
endforeach()

# GMP C interface is needed directly by the GMP backend and transitively by MPFR.
if(MPLAPACK_USES_GMP OR MPLAPACK_USES_MPFR)
  find_package(GMP REQUIRED)
endif()
if(MPLAPACK_USES_MPFR)
  find_package(MPFR REQUIRED)
  find_package(MPC REQUIRED)
endif()
if(MPLAPACK_USES_GMP OR MPLAPACK_USES_MPFR)
  if(NOT MPLAPACK_ENABLE_GMPFRXX_MKII)
    message(FATAL_ERROR "GMP/MPFR backends require MPLAPACK_ENABLE_GMPFRXX_MKII=ON")
  endif()
  set(MPLAPACK_GMPFRXX_MKII_ROOT
      "${CMAKE_CURRENT_BINARY_DIR}/external/i/GMPFRXX_MKII")
  set(MPLAPACK_GMPFRXX_MKII_VERSION "1.5.0")
  set(MPLAPACK_GMPFRXX_MKII_ARCHIVE
      "${CMAKE_CURRENT_SOURCE_DIR}/external/gmpfrxx_mkII/download/gmpfrxx_mkII.${MPLAPACK_GMPFRXX_MKII_VERSION}.tar.xz")
  set(MPLAPACK_GMPFRXX_MKII_STAMP
      "${MPLAPACK_GMPFRXX_MKII_ROOT}/.gmpfrxx_mkII-${MPLAPACK_GMPFRXX_MKII_VERSION}")
  if(NOT EXISTS "${MPLAPACK_GMPFRXX_MKII_STAMP}")
    find_program(MPLAPACK_TAR_EXECUTABLE tar REQUIRED)
    file(REMOVE_RECURSE "${MPLAPACK_GMPFRXX_MKII_ROOT}")
    file(MAKE_DIRECTORY "${MPLAPACK_GMPFRXX_MKII_ROOT}")
    execute_process(
      COMMAND "${MPLAPACK_TAR_EXECUTABLE}" -xJf "${MPLAPACK_GMPFRXX_MKII_ARCHIVE}"
              -C "${MPLAPACK_GMPFRXX_MKII_ROOT}" --strip-components=1
      COMMAND_ERROR_IS_FATAL ANY)
    file(WRITE "${MPLAPACK_GMPFRXX_MKII_STAMP}" "${MPLAPACK_GMPFRXX_MKII_VERSION}\n")
  endif()
endif()
# Keep in step with the libQD3 tarball bundled under external/qd.
set(MPLAPACK_QD_MIN_VERSION 1.6.0)
if(MPLAPACK_USES_QD)
  find_package(QD ${MPLAPACK_QD_MIN_VERSION} REQUIRED)
  # dd, td and qd are computed with libQD3's branch-free arithmetic (QD_BF;
  # mpblas/optimized/common/Rgemm_qd_ops_common.h).
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_INCLUDES "${QD_INCLUDE_DIR}")
  check_cxx_source_compiles([=[
#include <qd/dd_real.h>
#include <qd/td_real.h>
#include <qd/qd_real.h>
#if !defined(QD_BF_ADD) || !defined(QD_BF_MUL)
#error libQD3 without QD_BF
#endif
int main() { return 0; }
]=] MPLAPACK_QD_HAS_BF)
  unset(CMAKE_REQUIRED_INCLUDES)
  if(NOT MPLAPACK_QD_HAS_BF)
    message(FATAL_ERROR
      "libQD3 in ${QD_INCLUDE_DIR} is not built with branch-free arithmetic. "
      "MPLAPACK needs libQD3 configured with -DQD_ENABLE_BF=ON (QD_BF).")
  endif()
endif()
if(MPLAPACK_ENABLE_CUDA AND NOT MPLAPACK_ENABLE_DD)
  message(FATAL_ERROR "MPLAPACK_ENABLE_CUDA requires MPLAPACK_ENABLE_DD=ON")
endif()
if(MPLAPACK_ENABLE_QD_CUDA AND NOT MPLAPACK_ENABLE_QD)
  message(FATAL_ERROR "MPLAPACK_ENABLE_QD_CUDA requires MPLAPACK_ENABLE_QD=ON")
endif()
if(MPLAPACK_ENABLE_TD_CUDA AND NOT MPLAPACK_ENABLE_TD)
  message(FATAL_ERROR "MPLAPACK_ENABLE_TD_CUDA requires MPLAPACK_ENABLE_TD=ON")
endif()
if(MPLAPACK_ENABLE_MPFR_CUDA AND NOT (MPLAPACK_ENABLE_MPFR AND MPLAPACK_ENABLE_OPT))
  message(FATAL_ERROR
    "MPLAPACK_ENABLE_MPFR_CUDA requires MPLAPACK_ENABLE_MPFR=ON and MPLAPACK_ENABLE_OPT=ON")
endif()
set(_mplapack_mpc_cuda_bundled OFF)
if(MPLAPACK_ENABLE_MPFR_CUDA)
  if(MPLAPACK_MPC_CUDA_INCLUDE_DIR)
    if(NOT EXISTS "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}/mpc_cuda.cuh")
      message(FATAL_ERROR
        "MPLAPACK_MPC_CUDA_INCLUDE_DIR must point to the mpc_cuda include directory "
        "(containing mpc_cuda.cuh); see https://github.com/tkouya/mpc_cuda")
    endif()
    if(NOT EXISTS "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}/mpc_cuda/cu_fround.cuh")
      message(FATAL_ERROR "Installed mpc_cuda needs cu_fround.cuh; apply external/mpc_cuda/patches/patch-cu_freal-correctly-rounded-div-sqrt")
    endif()
    if(NOT MPLAPACK_MPC_CUDA_LIBRARY)
      set(MPLAPACK_MPC_CUDA_LIBRARY "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}/../lib/libmpc_cuda.a")
    endif()
    if(NOT EXISTS "${MPLAPACK_MPC_CUDA_LIBRARY}")
      message(FATAL_ERROR
        "MPLAPACK_MPC_CUDA_LIBRARY must point to libmpc_cuda.a built for MPLAPACK_CUDA_ARCHITECTURES")
    endif()
  else()
    # Build the bundled mpc_cuda (external/mpc_cuda) for every architecture of
    # MPLAPACK_CUDA_ARCHITECTURES (e.g. "80;90" for A100 and H100): the first
    # is its --with-cuda-arch, the others are added to its NVCC as -gencode.
    foreach(_arch IN LISTS MPLAPACK_CUDA_ARCHITECTURES)
      if(NOT _arch MATCHES "^[0-9]+[a-z]?$")
        message(FATAL_ERROR
          "The bundled mpc_cuda needs plain compute capabilities in "
          "MPLAPACK_CUDA_ARCHITECTURES (e.g. 80;90), not '${_arch}'")
      endif()
    endforeach()
    set(_mplapack_mpc_cuda_bundled ON)
    set(_mplapack_mpc_cuda_root "${CMAKE_CURRENT_BINARY_DIR}/external/i/MPC_CUDA")
    set(MPLAPACK_MPC_CUDA_INCLUDE_DIR "${_mplapack_mpc_cuda_root}/include")
    set(MPLAPACK_MPC_CUDA_LIBRARY "${_mplapack_mpc_cuda_root}/lib/libmpc_cuda.a")
    file(MAKE_DIRECTORY "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
  endif()
endif()
if(MPLAPACK_ENABLE_CUDA OR MPLAPACK_ENABLE_QD_CUDA OR MPLAPACK_ENABLE_TD_CUDA OR MPLAPACK_ENABLE_MPFR_CUDA)
  find_package(CUDAToolkit REQUIRED)
  set(CMAKE_CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # glibc 2.42 exposes C23 rsqrt declarations that conflict with CUDA 13.1.
    # X/Open keeps the POSIX declarations required by the C++ standard library.
    string(APPEND CMAKE_CUDA_FLAGS_INIT
      " -U_GNU_SOURCE -D_XOPEN_SOURCE=700")
  endif()
  enable_language(CUDA)
endif()
if(MPLAPACK_ENABLE_OPENCL)
  if(NOT MPLAPACK_ENABLE_BINARY128)
    message(FATAL_ERROR
      "MPLAPACK_ENABLE_OPENCL requires MPLAPACK_ENABLE_BINARY128=ON")
  endif()
  find_package(OpenCL REQUIRED)
endif()

find_package(OpenMP QUIET COMPONENTS CXX)

# -----------------------------------------------------------------------------
# binary128 / binary80 capability detection -> config-header substitutions
# -----------------------------------------------------------------------------
include(MplapackDetectBinary128)
include(MplapackDetectBinary80)

# -----------------------------------------------------------------------------
# Generated headers: mplapack_config.h and iMlaver.cpp
# -----------------------------------------------------------------------------
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/mplapack_config.h.in"
  "${CMAKE_CURRENT_BINARY_DIR}/include/mplapack_config.h"
  @ONLY)

set(mplapack_ver_major ${PROJECT_VERSION_MAJOR})
set(mplapack_ver_minor ${PROJECT_VERSION_MINOR})
set(mplapack_ver_patch ${PROJECT_VERSION_PATCH})
string(REPLACE "." ";" _lapack_ver_list "${MPLAPACK_LAPACK_VERSION}")
list(GET _lapack_ver_list 0 LAPACK_VER_MAJOR)
list(GET _lapack_ver_list 1 LAPACK_VER_MINOR)
list(GET _lapack_ver_list 2 LAPACK_VER_PATCH)
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/reference/iMlaver.cpp.in"
  "${CMAKE_CURRENT_BINARY_DIR}/generated/iMlaver.cpp"
  @ONLY)

# Include directories shared by every backend target (BUILD interface).
# The build dir comes first so the CMake-generated mplapack_config.h always
# wins over any stale in-source copy left behind by an autotools configure
# (which writes include/mplapack_config.h into the source tree).
set(MPLAPACK_INCLUDE_BUILD_DIRS
  "${CMAKE_CURRENT_BINARY_DIR}/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/include")

# -----------------------------------------------------------------------------
# Source lists (shared by all backends)
# -----------------------------------------------------------------------------
file(GLOB MPBLAS_SOURCES CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/reference/*.cpp")

file(GLOB MPLAPACK_SOURCES CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/reference/*.cpp")
# iMlaver.cpp is generated from iMlaver.cpp.in; drop any in-tree copy and use ours.
list(FILTER MPLAPACK_SOURCES EXCLUDE REGEX "/iMlaver\\.cpp$")
list(APPEND MPLAPACK_SOURCES "${CMAKE_CURRENT_BINARY_DIR}/generated/iMlaver.cpp")

include(MplapackBackends)

# Track the targets we create so install/export can pick them up.
set(MPLAPACK_INSTALL_TARGETS "")

# A flag every backend can use; only DD strictly needs it, but it is harmless.
check_cxx_compiler_flag("-ffp-contract=off" MPLAPACK_HAS_FP_CONTRACT_OFF)

# -----------------------------------------------------------------------------
# Backends
# -----------------------------------------------------------------------------
# One library (and one optimized library) per enabled row of backends.txt.
foreach(_b IN LISTS MPLAPACK_BACKENDS)
  string(TOUPPER "${_b}" _B)
  if(NOT MPLAPACK_ENABLE_${_B})
    continue()
  endif()
  mplapack_add_backend(${_b} MPLAPACK_BUILD_WITH_${_B})
  mplapack_configure_backend_traits(mplapack_${_b} ${_b})
  list(APPEND MPLAPACK_INSTALL_TARGETS mplapack_${_b})
  if(MPLAPACK_ENABLE_OPT)
    mplapack_add_opt_backend(${_b})
    if(_b STREQUAL "dd")
      target_compile_definitions(mplapack_dd_opt PRIVATE MPLAPACK_USE_RCHASE)
    endif()
    mplapack_configure_backend_traits(mplapack_${_b}_opt ${_b})
    list(APPEND MPLAPACK_INSTALL_TARGETS mplapack_${_b}_opt)
  endif()
endforeach()
# The quad-double kernels of the optimized Rgemm (mpblas/optimized/common)
# rely on uncontracted floating-point operations, as dd and td do.
if(TARGET mplapack_qd_opt)
  mplapack_configure_dd_arithmetic(mplapack_qd_opt)
endif()

# dd/td/qd Level 1/2/3 BLAS on the GPU (dispatchers and host side).
file(GLOB _mplapack_blas_cuda_sources CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/common/blas_cuda/*.cpp")
set(_mplapack_tri_dispatchers ${_mplapack_blas_cuda_sources})
list(FILTER _mplapack_tri_dispatchers INCLUDE REGEX "/[RC]t[rpb]sv\\.cpp$")
set(_mplapack_blas1_dispatchers ${_mplapack_blas_cuda_sources})
list(FILTER _mplapack_blas1_dispatchers INCLUDE REGEX "/(Raxpy|Rcopy|Rdot|Cdotc|Cdotu|Rasum|RCasum|Rnrm2|RCnrm2|iRamax|iCamax)\\.cpp$")

foreach(_b dd td qd)
  set_property(SOURCE "mpblas/optimized/${_b}/cuda/Rgemm_gpu_cuda.cu"
    "mpblas/optimized/${_b}/cuda/Rpotrf_gpu_cuda.cu"
    "mpblas/optimized/${_b}/cuda/Rgetrf_gpu_cuda.cu"
    "mpblas/optimized/${_b}/cuda/Rsolver_gpu_cuda.cu"
    "mpblas/optimized/${_b}/cuda/Rinverse_gpu_cuda.cu" APPEND PROPERTY
    COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
endforeach()

foreach(_b dd td qd mpfr)
  set(_solver_${_b}_sources "")
  foreach(_r Rgetrs Rpotrs Rgesv Rposv Cgetrs Cpotrs Cgesv Cposv)
    list(APPEND _solver_${_b}_sources "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${_b}/cuda/${_r}.cpp")
  endforeach()
endforeach()
foreach(_b dd td qd)
  set(_inverse_${_b}_sources "")
  foreach(_r Rtrtri Ctrtri Rlauum Clauum Rpotri Cpotri Rgetri Cgetri)
    list(APPEND _inverse_${_b}_sources "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${_b}/cuda/${_r}.cpp")
  endforeach()
endforeach()

if(MPLAPACK_ENABLE_CUDA)
  file(GLOB _mplapack_cuda_sources CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/*.cu")
  set_property(SOURCE "mpblas/optimized/dd/cuda/Rsteqr_gpu_cuda.cu" "mpblas/optimized/dd/cuda/Rqr_gpu_cuda.cu" APPEND PROPERTY
    COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
  # Split kernels are textually included by the CUDA translation units.
  list(FILTER _mplapack_cuda_sources EXCLUDE REGEX
    "/(Rgemm_(fermi|tesla)_(NN|NT|TN|TT)_[0p]|Rsyrk_[NT][LU]_[0p])\\.cu$")
  # cuda/Rgemm.cpp and the Level 1/2/3 BLAS of optimized/common/blas_cuda
  # shadow the same-stem CPU files; Rgemm_gpu_cuda.cu (kernels of
  # mpblas/optimized/common), Rsyrk_legacy_cuda.cu and the *_bridge_cuda.cpp
  # files are helpers.
  mplapack_add_accelerator_backend(dd cuda ${_mplapack_cuda_sources} ${_solver_dd_sources} ${_inverse_dd_sources}
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Rgemm.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Rgemm_bridge_cuda.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Rpotrf.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Rbdsqr.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Cbdsqr.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Rsteqr.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Csteqr.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Cpotrf.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Rgetrf.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/Cgetrf.cpp"
    ${_mplapack_blas_cuda_sources})
  target_compile_definitions(mplapack_dd_opt_cuda PRIVATE MPLAPACK_QR_BACKEND=1 MPLAPACK_USE_RCHASE)
  target_sources(mplapack_dd_opt_cuda PRIVATE
    mplapack/optimized/common/Rqr.cpp
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda/dd_real_cuda.h")
  target_include_directories(mplapack_dd_opt_cuda PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/dd/cuda")
  target_link_libraries(mplapack_dd_opt_cuda PUBLIC QD::QD CUDA::cudart CUDA::cublas)
  mplapack_configure_dd_arithmetic(mplapack_dd_opt_cuda)
  # The double-double device arithmetic must not be contracted into FMAs.
  target_compile_options(mplapack_dd_opt_cuda PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
  set_target_properties(mplapack_dd_opt_cuda PROPERTIES
    CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
    CUDA_STANDARD 17
    CUDA_STANDARD_REQUIRED ON)
  mplapack_add_unique_symbol_post_build(mplapack_dd_opt_cuda)
  list(APPEND MPLAPACK_INSTALL_TARGETS mplapack_dd_opt_cuda)
endif()

# qd and td CUDA libraries: Rgemm and Level 1/2/3 BLAS of
# mpblas/optimized/common on the GPU.
foreach(_b qd td)
  string(TOUPPER "${_b}" _B)
  if(NOT MPLAPACK_ENABLE_${_B}_CUDA)
    continue()
  endif()
  # cuda/Rgemm.cpp shadows optimized/<b>/Rgemm.cpp and common/blas_cuda/R*.cpp
  # the CPU dispatchers of common/blas; the *_cuda files are helpers.
  set(_dir "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${_b}/cuda")
  set_property(SOURCE "${_dir}/Rsteqr_gpu_cuda.cu" APPEND PROPERTY
    COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
  mplapack_add_accelerator_backend(${_b} cuda ${_solver_${_b}_sources} ${_inverse_${_b}_sources}
    "${_dir}/Rsolver_gpu_cuda.cu" "${_dir}/Rinverse_gpu_cuda.cu"
    "${_dir}/Rgemm.cpp" "${_dir}/Rgemm_bridge_cuda.cpp" "${_dir}/Rgemm_gpu_cuda.cu"
    "${_dir}/Rbdsqr.cpp" "${_dir}/Cbdsqr.cpp"
    "${_dir}/Rsteqr.cpp" "${_dir}/Csteqr.cpp" "${_dir}/Rsteqr_gpu_cuda.cu"
    "${_dir}/Rpotrf.cpp" "${_dir}/Cpotrf.cpp" "${_dir}/Rpotrf_gpu_cuda.cu"
    "${_dir}/Rgetrf.cpp" "${_dir}/Cgetrf.cpp" "${_dir}/Rgetrf_gpu_cuda.cu"
    ${_mplapack_blas_cuda_sources})
  target_compile_definitions(mplapack_${_b}_opt_cuda PRIVATE MPLAPACK_QR_BACKEND=1)
  target_sources(mplapack_${_b}_opt_cuda PRIVATE mplapack/optimized/common/Rqr.cpp "${_dir}/Rqr_gpu_cuda.cu")
  set_property(SOURCE "${_dir}/Rqr_gpu_cuda.cu" APPEND PROPERTY COMPILE_OPTIONS "-Xcompiler=-ffp-contract=off")
  target_link_libraries(mplapack_${_b}_opt_cuda PUBLIC QD::QD CUDA::cudart CUDA::cublas)
  mplapack_configure_dd_arithmetic(mplapack_${_b}_opt_cuda)
  target_compile_options(mplapack_${_b}_opt_cuda PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
  set_target_properties(mplapack_${_b}_opt_cuda PROPERTIES
    CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
    CUDA_STANDARD 17
    CUDA_STANDARD_REQUIRED ON)
  mplapack_add_unique_symbol_post_build(mplapack_${_b}_opt_cuda)
  list(APPEND MPLAPACK_INSTALL_TARGETS mplapack_${_b}_opt_cuda)
endforeach()

foreach(_b dd td qd)
  set(_target mplapack_${_b}_opt_cuda)
  if(TARGET ${_target})
    if(NOT MPLAPACK_HAS_FP_CONTRACT_OFF)
      message(FATAL_ERROR "CUDA SYTRD requires host -ffp-contract=off")
    endif()
    set(_trd "mpblas/optimized/${_b}/cuda/Rsytrd_gpu_cuda.cu")
    set_property(SOURCE "${_trd}" APPEND PROPERTY
      COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
    set(_brd "mpblas/optimized/${_b}/cuda/Rgebrd_gpu_cuda.cu")
    set_property(SOURCE "${_brd}" APPEND PROPERTY
      COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
    target_sources(${_target} PRIVATE mplapack/optimized/gebrd/brd.cpp)
    target_compile_definitions(${_target} PRIVATE MPLAPACK_GEBRD_BACKEND=1)
    if(NOT _b STREQUAL "dd") # both already in the dd CUDA glob
      target_sources(${_target} PRIVATE "${_trd}" "${_brd}")
    endif()
    target_sources(${_target} PRIVATE mplapack/optimized/sytrd/host.cpp)
    target_compile_definitions(${_target} PRIVATE MPLAPACK_SYTRD_BACKEND=1)
  endif()
endforeach()

if(_mplapack_mpc_cuda_bundled)
  include(ExternalProject)
  set(_mplapack_external "${CMAKE_CURRENT_SOURCE_DIR}/external")
  set(_mplapack_mpc_cuda_nvcc "${CMAKE_CUDA_COMPILER}")
  if(CMAKE_CUDA_HOST_COMPILER)
    string(APPEND _mplapack_mpc_cuda_nvcc " -ccbin ${CMAKE_CUDA_HOST_COMPILER}")
  endif()
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # the glibc 2.42 / CUDA 13.1 rsqrt conflict, as for CMAKE_CUDA_FLAGS_INIT
    string(APPEND _mplapack_mpc_cuda_nvcc " -U_GNU_SOURCE -D_XOPEN_SOURCE=700")
  endif()
  list(GET MPLAPACK_CUDA_ARCHITECTURES 0 _mplapack_mpc_cuda_arch)
  set(_mplapack_mpc_cuda_extra_archs ${MPLAPACK_CUDA_ARCHITECTURES})
  list(REMOVE_AT _mplapack_mpc_cuda_extra_archs 0)
  foreach(_arch IN LISTS _mplapack_mpc_cuda_extra_archs)
    string(APPEND _mplapack_mpc_cuda_nvcc " -gencode arch=compute_${_arch},code=sm_${_arch}")
  endforeach()
  # mpc_cuda derives the CUDA library directory from NVCC, which now has flags
  set(_mplapack_mpc_cuda_libdir "${CUDAToolkit_LIBRARY_DIR}")
  # mpc_cuda builds from the GMP/MPFR/MPC sources of external/{gmp,mpfr,mpc}
  # and must not be built in parallel.
  find_program(MPLAPACK_PATCH_EXECUTABLE patch REQUIRED)
  set(_mplapack_mpc_cuda_patch "${_mplapack_external}/mpc_cuda/patches/patch-cu_freal-correctly-rounded-div-sqrt")
  set(_mplapack_mpc_cuda_zero_patch "${_mplapack_external}/mpc_cuda/patches/patch-cu_freal-zero-sign")
  ExternalProject_Add(mpc_cuda_bundled
    URL "${_mplapack_external}/mpc_cuda/download/mpc_cuda-0.0.2-dev-0f219b0.tar.xz"
    URL_HASH SHA256=ddb4e96084250f49ca3f5f268eb6fffb145d8811cc985ecb774a13b054b4a209
    PREFIX "${CMAKE_CURRENT_BINARY_DIR}/external/mpc_cuda"
    PATCH_COMMAND
      ${CMAKE_COMMAND} -E tar xf "${_mplapack_external}/gmp/download/gmp-6.3.0.tar.xz"
      COMMAND ${CMAKE_COMMAND} -E tar xf "${_mplapack_external}/mpfr/download/mpfr-4.2.2.tar.bz2"
      COMMAND ${CMAKE_COMMAND} -E tar xf "${_mplapack_external}/mpc/download/mpc-1.4.1.tar.xz"
      COMMAND "${MPLAPACK_PATCH_EXECUTABLE}" -p1 --batch -i "${_mplapack_mpc_cuda_patch}"
      COMMAND "${MPLAPACK_PATCH_EXECUTABLE}" -p1 --batch -i "${_mplapack_mpc_cuda_zero_patch}"
    CONFIGURE_COMMAND <SOURCE_DIR>/configure "--prefix=${_mplapack_mpc_cuda_root}"
      "--with-cuda-arch=sm_${_mplapack_mpc_cuda_arch}" "NVCC=${_mplapack_mpc_cuda_nvcc}"
    BUILD_IN_SOURCE ON
    # C locale: tools/build_lib.sh prunes objects with sort | comm (see
    # external/mpc_cuda/Makefile.am)
    BUILD_COMMAND ${CMAKE_COMMAND} -E env MAKEFLAGS= LC_ALL=C "CUDA_LIBDIR=${_mplapack_mpc_cuda_libdir}" make -j1
    INSTALL_COMMAND ${CMAKE_COMMAND} -E env MAKEFLAGS= make -j1 install
    BUILD_BYPRODUCTS "${MPLAPACK_MPC_CUDA_LIBRARY}")
  # A changed patch invalidates download/extract, not just patch: never apply
  # an updated diff on top of an already patched source tree.
  ExternalProject_Add_Step(mpc_cuda_bundled patch_input
    INDEPENDENT TRUE
    DEPENDEES mkdir DEPENDERS download
    DEPENDS "${_mplapack_mpc_cuda_patch}" "${_mplapack_mpc_cuda_zero_patch}")
endif()

if(MPLAPACK_ENABLE_MPFR_CUDA)
  # cuda/Rgemm.cpp shadows optimized/mpfr/Rgemm.cpp and the Level 1/2/3
  # cuda/R*.cpp the dispatchers of optimized/common/blas (whose CPU code they
  # call through common/blas/*_omp.cpp); the *_cuda files are helpers.
  set(_mplapack_mpfr_cuda_dir "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/mpfr/cuda")
  set(_mplapack_mpfr_cuda_l3 "")
  foreach(_r Rsyrk Rsyr2k Rsymm Rtrmm Rtrsm Rgemv Rsymv Rtrmv Rger Rsyr Rsyr2 Rscal Rswap Rrot)
    list(APPEND _mplapack_mpfr_cuda_l3 "${_mplapack_mpfr_cuda_dir}/${_r}.cpp")
  endforeach()
  # The complex BLAS (and Rgemmtr): the dispatchers of common/blas_cuda
  # (also those of dd/td/qd) on Cblas_mpfr_bridge_cuda.cpp.
  # The device code of the complex BLAS, split for parallel compilation;
  # MPLAPACK_MPFR_CUDA_RT_LARGE adds the 8192/16384-bit runtime-precision
  # types (their device code takes long to compile).
  set(_mplapack_mpfr_cuda_cblas_device "")
  foreach(_f Cblas_mpfr_device_cuda Cblas_mpfr_device_rt_cuda Cblas_mpfr_device_rt64_cuda
             Cblas_mpfr_device_rt128_cuda Cblas_mpfr_device_rt256_cuda)
    list(APPEND _mplapack_mpfr_cuda_cblas_device "${_mplapack_mpfr_cuda_dir}/${_f}.cu")
  endforeach()
  set(_mplapack_mpfr_cuda_cblas ${_mplapack_blas_cuda_sources})
  list(FILTER _mplapack_mpfr_cuda_cblas INCLUDE REGEX "/(C[A-Za-z0-9]+|Rtrsv|Rtbsv|Rtpsv|Rgemmtr|Rsbmv|Rspmv|Rgbmv|Rtbmv|Rtpmv|Rspr|Rspr2|Raxpy|Rcopy|Rdot|Rasum|RCasum|Rnrm2|RCnrm2|iRamax|iCamax)\\.cpp$")
  list(FILTER _mplapack_mpfr_cuda_cblas EXCLUDE REGEX "/Cblas_bridge_cuda\\.cpp$")
  set(_inverse_mpfr_sources "")
  foreach(_routine Rtrtri Ctrtri Rlauum Clauum Rpotri Cpotri Rgetri Cgetri)
    list(APPEND _inverse_mpfr_sources "${_mplapack_mpfr_cuda_dir}/${_routine}.cpp")
  endforeach()
  # Keep the original ORG/UNG bodies as fallbacks only in this target.
  foreach(_form Rorgqr Rorglq Rorgql Cungqr Cunglq Cungql)
    set_property(SOURCE "mplapack/reference/${_form}.cpp" APPEND PROPERTY COMPILE_DEFINITIONS
      "$<$<STREQUAL:$<TARGET_PROPERTY:NAME>,mplapack_mpfr_opt_cuda>:${_form}=${_form}_mpfr_fallback>")
  endforeach()
  mplapack_add_accelerator_backend(mpfr cuda ${_solver_mpfr_sources} ${_inverse_mpfr_sources}
    "${_mplapack_mpfr_cuda_dir}/org.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rsytrd.cpp"
    "${_mplapack_mpfr_cuda_dir}/Chetrd.cpp"
    "${_mplapack_mpfr_cuda_dir}/panel_overlap.h"
    "${_mplapack_mpfr_cuda_dir}/sytrd_device_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rbdsqr.cpp"
    "${_mplapack_mpfr_cuda_dir}/Cbdsqr.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rsteqr.cpp"
    "${_mplapack_mpfr_cuda_dir}/Csteqr.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rfreal_blas.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rfreal_blas_512.cpp"
    "${_mplapack_mpfr_cuda_dir}/steqr_device_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rgetrf.cpp"
    "${_mplapack_mpfr_cuda_dir}/Cgetrf.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rpotrf.cpp"
    "${_mplapack_mpfr_cuda_dir}/Cpotrf.cpp"
    "${_mplapack_mpfr_cuda_dir}/Cfactor_bridge_cuda.cpp"
    "${_mplapack_mpfr_cuda_dir}/Cfactor_device_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Cfactor_rt_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rinverse_bridge_cuda.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rinverse_device_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rinverse_rt_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rinverse_dynamic_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rfactor_bridge_cuda.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rfactor_device_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rfactor_rt_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rgemm.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rgemm_bridge_cuda.cpp"
    "${_mplapack_mpfr_cuda_dir}/Rgemm_device_cuda.cu"
    "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.cu"
    ${_mplapack_mpfr_cuda_l3}
    "${_mplapack_mpfr_cuda_dir}/blas3_bridge_cuda.cpp"
    "${_mplapack_mpfr_cuda_dir}/blas3_device_cuda.cu"
    ${_mplapack_mpfr_cuda_cblas}
    "${_mplapack_mpfr_cuda_dir}/Cblas_mpfr_bridge_cuda.cpp"
    ${_mplapack_mpfr_cuda_cblas_device})
  if(MPLAPACK_MPFR_CUDA_RT_LARGE)
    target_compile_definitions(mplapack_mpfr_opt_cuda PRIVATE MPLAPACK_MPFR_CUDA_RT_LARGE)
  endif()
  target_sources(mplapack_mpfr_opt_cuda PRIVATE
    mplapack/optimized/sytrd/host.cpp
    "${_mplapack_mpfr_cuda_dir}/Rgemm_kernel_cuda.h"
    "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.h")
  target_include_directories(mplapack_mpfr_opt_cuda
    PUBLIC "$<BUILD_INTERFACE:${MPLAPACK_GMPFRXX_MKII_ROOT}/include>"
    PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}" "${_mplapack_mpfr_cuda_dir}")
  target_link_libraries(mplapack_mpfr_opt_cuda
    PUBLIC MPC::MPC MPFR::MPFR GMP::GMP CUDA::cudart
    PRIVATE "${MPLAPACK_MPC_CUDA_LIBRARY}")
  # cu_mpfr (Rgemm_rt_cuda.cu) is relocatable device code from libmpc_cuda.a;
  # resolve it inside the library so that C++ programs can link it normally.
  target_compile_options(mplapack_mpfr_opt_cuda PRIVATE
    "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
  set_target_properties(mplapack_mpfr_opt_cuda PROPERTIES
    CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
    CUDA_STANDARD 17
    CUDA_STANDARD_REQUIRED ON
    CUDA_SEPARABLE_COMPILATION ON
    CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  if(_mplapack_mpc_cuda_bundled)
    add_dependencies(mplapack_mpfr_opt_cuda mpc_cuda_bundled)
  endif()
  mplapack_add_unique_symbol_post_build(mplapack_mpfr_opt_cuda)
  list(APPEND MPLAPACK_INSTALL_TARGETS mplapack_mpfr_opt_cuda)
endif()

include(cmake/MplapackSolverTests.cmake)
include(cmake/MplapackInverseTests.cmake)

if(MPLAPACK_ENABLE_OPENCL)
  file(GLOB _mplapack_opencl_sources CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/binary128/opencl/*.cpp")
  set_source_files_properties(${_mplapack_opencl_sources} PROPERTIES
    COMPILE_DEFINITIONS CL_TARGET_OPENCL_VERSION=120)
  mplapack_add_accelerator_backend(
    binary128 opencl ${_mplapack_opencl_sources})
  target_sources(mplapack_binary128_opt_opencl PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/binary128/opencl/OclHelper.hpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/binary128/opencl/cpp_kernel.h")
  target_include_directories(mplapack_binary128_opt_opencl PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/binary128/opencl")
  target_link_libraries(mplapack_binary128_opt_opencl PUBLIC OpenCL::OpenCL)
  if(MPLAPACK_BINARY128_EXTRA_LIBS)
    target_link_libraries(mplapack_binary128_opt_opencl PUBLIC
      ${MPLAPACK_BINARY128_EXTRA_LIBS})
  endif()
  mplapack_add_unique_symbol_post_build(mplapack_binary128_opt_opencl)
  list(APPEND MPLAPACK_INSTALL_TARGETS mplapack_binary128_opt_opencl)
endif()

if(NOT MPLAPACK_INSTALL_TARGETS)
  message(FATAL_ERROR "No MPLAPACK backend enabled; enable at least one "
                      "MPLAPACK_ENABLE_<backend> option.")
endif()

# -----------------------------------------------------------------------------
# Optional components
# -----------------------------------------------------------------------------
if(MPLAPACK_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()
if(MPLAPACK_BUILD_TESTS)
  enable_testing()
  if(UNIX)
    add_executable(eigen_cuda_policy_test mplapack/optimized/common/test/eigen_cuda_policy_test.cpp)
    find_package(Threads REQUIRED)
    target_link_libraries(eigen_cuda_policy_test PRIVATE Threads::Threads)
    add_test(NAME eigen_cuda_policy COMMAND eigen_cuda_policy_test)
    add_executable(lapack_cuda_policy_test mplapack/optimized/common/test/lapack_cuda_policy_test.cpp)
    add_test(NAME lapack_cuda_policy COMMAND lapack_cuda_policy_test)
    if(TARGET OpenMP::OpenMP_CXX)
      add_executable(lapack_cuda_policy_omp_test mplapack/optimized/common/test/lapack_cuda_policy_test.cpp
        mplapack/optimized/common/cuda_threads.cpp)
      target_compile_definitions(lapack_cuda_policy_omp_test PRIVATE MPLAPACK_CUDA_THREAD_HELPER)
      target_link_libraries(lapack_cuda_policy_omp_test PRIVATE OpenMP::OpenMP_CXX)
      add_test(NAME lapack_cuda_policy_omp COMMAND lapack_cuda_policy_omp_test)
      add_executable(eigen_cuda_policy_omp_test mplapack/optimized/common/test/eigen_cuda_policy_test.cpp)
      target_link_libraries(eigen_cuda_policy_omp_test PRIVATE OpenMP::OpenMP_CXX Threads::Threads)
      add_test(NAME eigen_cuda_policy_omp COMMAND eigen_cuda_policy_omp_test)
    endif()
    set(_cuda_precision_libs)
    foreach(b dd td qd mpfr)
      if(TARGET mplapack_${b}_opt_cuda)
        set(_cuda_lib mplapack_${b}_opt_cuda)
        if(BUILD_SHARED_LIBS)
          # Shared linking localizes hidden globals. Check the original objects
          # alongside the DSO, grouped by precision, without hitting ARG_MAX.
          set(_symbols "${CMAKE_CURRENT_BINARY_DIR}/${_cuda_lib}-$<CONFIG>.symbols")
          file(GENERATE OUTPUT "${_symbols}" CONTENT
            "$<TARGET_FILE:${_cuda_lib}>\n$<JOIN:$<TARGET_OBJECTS:${_cuda_lib}>,\n>\n")
          list(APPEND _cuda_precision_libs "@${_symbols}")
        else()
          list(APPEND _cuda_precision_libs "$<TARGET_FILE:${_cuda_lib}>")
        endif()
        if(TARGET mplapack_${b}_opt)
          find_package(Python3 QUIET COMPONENTS Interpreter)
          if(Python3_Interpreter_FOUND)
            foreach(flavor opt opt_cuda)
              add_executable(${b}_${flavor}_dispatch_hash mplapack/optimized/common/test/dispatch_hash.cpp)
              target_link_libraries(${b}_${flavor}_dispatch_hash PRIVATE mplapack_${b}_${flavor})
            endforeach()
            target_compile_definitions(${b}_opt_cuda_dispatch_hash PRIVATE DISPATCH_CUDA)
            target_link_libraries(${b}_opt_cuda_dispatch_hash PRIVATE CUDA::cudart)
            add_test(NAME ${b}_cuda_dispatch_hash COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/common/test/dispatch_hash.py ${b}
              $<TARGET_FILE:${b}_opt_dispatch_hash> $<TARGET_FILE:${b}_opt_cuda_dispatch_hash> 4)
            set_tests_properties(${b}_cuda_dispatch_hash PROPERTIES RUN_SERIAL TRUE SKIP_RETURN_CODE 77)
            if(TARGET OpenMP::OpenMP_CXX)
              add_test(NAME ${b}_cuda_dispatch_hash_many COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/common/test/dispatch_hash.py ${b}
                $<TARGET_FILE:${b}_opt_dispatch_hash> $<TARGET_FILE:${b}_opt_cuda_dispatch_hash> 9)
              set_tests_properties(${b}_cuda_dispatch_hash_many PROPERTIES RUN_SERIAL TRUE SKIP_RETURN_CODE 77)
            endif()
          endif()
        endif()
      endif()
    endforeach()
    list(LENGTH _cuda_precision_libs _cuda_precision_count)
    if(_cuda_precision_count GREATER 1)
      add_test(NAME cuda_precision_symbols COMMAND bash
        "${CMAKE_CURRENT_SOURCE_DIR}/misc/check_cuda_precision_symbols.sh"
        "${CMAKE_NM}" ${_cuda_precision_libs})
    endif()
  endif()
  foreach(b IN LISTS MPLAPACK_BACKENDS)
    if(TARGET mplapack_${b})
      add_test(NAME unique_symbols_${b}
        COMMAND ${MPLAPACK_CHECK_UNIQUE_SYMBOLS_ENV}
                "${CMAKE_CURRENT_SOURCE_DIR}/misc/check_unique_symbols.sh"
                "$<TARGET_FILE:mplapack_${b}>")
    endif()
    if(TARGET mplapack_${b}_opt)
      add_test(NAME unique_symbols_${b}_opt
        COMMAND ${MPLAPACK_CHECK_UNIQUE_SYMBOLS_ENV}
                "${CMAKE_CURRENT_SOURCE_DIR}/misc/check_unique_symbols.sh"
                "$<TARGET_FILE:mplapack_${b}_opt>")
    endif()
  endforeach()
  foreach(accelerator dd_opt_cuda qd_opt_cuda td_opt_cuda mpfr_opt_cuda binary128_opt_opencl)
    if(TARGET mplapack_${accelerator})
      add_test(NAME unique_symbols_${accelerator}
        COMMAND ${MPLAPACK_CHECK_UNIQUE_SYMBOLS_ENV}
                "${CMAKE_CURRENT_SOURCE_DIR}/misc/check_unique_symbols.sh"
                "$<TARGET_FILE:mplapack_${accelerator}>")
    endif()
  endforeach()
  # Shared by both test directories: executable-owned test overrides rely on the
  # linker keeping the first (overriding) definition of duplicated symbols.
  include(CheckLinkerFlag)
  check_linker_flag(CXX "-Wl,--allow-multiple-definition" MPLAPACK_LD_ALLOW_MULTIDEF)
  # The mpblas/mplapack correctness tests compare against a reference Fortran
  # BLAS/LAPACK and need its Fortran runtime.
  include(MplapackReferenceLapack)
  find_library(MPLAPACK_GFORTRAN_LIBRARY NAMES gfortran)
  add_subdirectory(mpblas/test)
  # Optimized CPU Rgemm of dd/td/qd/binary128: the blocked engine bit-identical
  # to the OpenMP loops; Winograd, Ozaki (and the branch-free td/qd kernels)
  # exact on integers and bounded on reals.
  set(_mplapack_opt_common "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/common")
  # Parallel Level 1/2/3 BLAS (real: Rblas_omp_test, complex: Cblas_omp_test)
  # of every optimized library (common/blas): bit-identical to the reference
  # routines.
  foreach(b IN LISTS MPLAPACK_BACKENDS)
    if(TARGET mplapack_${b}_opt)
      add_executable(${b}_opt_Rblas1_fast_test "${_mplapack_opt_common}/test/Rblas1_fast_test.cpp")
      target_link_libraries(${b}_opt_Rblas1_fast_test PRIVATE mplapack_${b}_opt)
      add_test(NAME ${b}_opt_Rblas1_fast COMMAND ${b}_opt_Rblas1_fast_test)
      set_tests_properties(${b}_opt_Rblas1_fast PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      add_executable(${b}_opt_Rblas_omp_test "${_mplapack_opt_common}/test/Rblas_omp_test.cpp")
      target_link_libraries(${b}_opt_Rblas_omp_test PRIVATE mplapack_${b}_opt)
      add_test(NAME ${b}_opt_Rblas_omp COMMAND ${b}_opt_Rblas_omp_test)
      set_tests_properties(${b}_opt_Rblas_omp PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      add_executable(${b}_opt_Cblas_omp_test "${_mplapack_opt_common}/test/Cblas_omp_test.cpp")
      target_link_libraries(${b}_opt_Cblas_omp_test PRIVATE mplapack_${b}_opt)
      add_test(NAME ${b}_opt_Cblas_omp COMMAND ${b}_opt_Cblas_omp_test)
      set_tests_properties(${b}_opt_Cblas_omp PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      if(b STREQUAL "double")
        add_executable(double_opt_Rblas_triangle_test "${_mplapack_opt_common}/test/Rblas_triangle_test.cpp")
        target_link_libraries(double_opt_Rblas_triangle_test PRIVATE mplapack_double_opt)
        add_test(NAME double_opt_Rblas_triangle COMMAND double_opt_Rblas_triangle_test)
        set_tests_properties(double_opt_Rblas_triangle PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77)
      endif()
      if(b STREQUAL "dd")
        add_executable(dd_opt_Rchase_test mplapack/optimized/common/test/Rchase_test.cpp)
        target_link_libraries(dd_opt_Rchase_test PRIVATE mplapack_dd_opt)
        mplapack_configure_dd_arithmetic(dd_opt_Rchase_test)
        add_test(NAME dd_opt_Rchase COMMAND dd_opt_Rchase_test)
        add_test(NAME dd_opt_Rchase_off COMMAND dd_opt_Rchase_test)
        set_tests_properties(dd_opt_Rchase_off PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_BLAS_SIMD=0")
        set_tests_properties(dd_opt_Rchase PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_BLAS_SIMD=1")
      endif()
      add_executable(${b}_opt_Rlapack_omp_test "${_mplapack_opt_common}/test/Rlapack_omp_test.cpp")
      target_link_libraries(${b}_opt_Rlapack_omp_test PRIVATE mplapack_${b}_opt)
      add_test(NAME ${b}_opt_Rlapack_omp COMMAND ${b}_opt_Rlapack_omp_test)
      set_tests_properties(${b}_opt_Rlapack_omp PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      add_executable(${b}_opt_Rgemm_winograd_omp_test "${_mplapack_opt_common}/test/Rgemm_winograd_omp_test.cpp")
      target_link_libraries(${b}_opt_Rgemm_winograd_omp_test PRIVATE mplapack_${b}_opt)
      add_test(NAME ${b}_opt_Rgemm_winograd_omp COMMAND ${b}_opt_Rgemm_winograd_omp_test)
      set_tests_properties(${b}_opt_Rgemm_winograd_omp PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
    endif()
  endforeach()
  foreach(b dd td qd binary128)
    if(TARGET mplapack_${b}_opt)
      string(TOUPPER "${b}" _B)
      add_executable(${b}_opt_Rgemm_test "${_mplapack_opt_common}/test/Rgemm_opt_test.cpp")
      target_compile_definitions(${b}_opt_Rgemm_test PRIVATE RGEMM_TEST_${_B})
      target_link_libraries(${b}_opt_Rgemm_test PRIVATE mplapack_${b}_opt)
      add_test(NAME ${b}_opt_Rgemm COMMAND ${b}_opt_Rgemm_test)
    endif()
  endforeach()
  # Full factorization gates, CPU and GPU-BLAS-per-call variants.
  foreach(b IN LISTS MPLAPACK_BACKENDS)
    foreach(flavor opt opt_cuda)
      if(NOT TARGET mplapack_${b}_${flavor})
        continue()
      endif()
      set(_factor ${b}_${flavor}_Rfactor_test)
      add_executable(${_factor} mplapack/optimized/common/test/Rfactor_test.cpp)
      target_link_libraries(${_factor} PRIVATE mplapack_${b}_${flavor})
      mplapack_configure_dd_arithmetic(${_factor})
      if(flavor STREQUAL "opt_cuda")
        target_compile_definitions(${_factor} PRIVATE MPLAPACK_FACTOR_CUDA)
        target_link_libraries(${_factor} PRIVATE CUDA::cudart)
      endif()
      foreach(mode default fast)
        add_test(NAME ${b}_${flavor}_Rfactor_${mode} COMMAND ${_factor})
        if(mode STREQUAL "fast")
          set(_fast 1)
        else()
          set(_fast 0)
        endif()
        set_tests_properties(${b}_${flavor}_Rfactor_${mode} PROPERTIES
          ENVIRONMENT "OMP_NUM_THREADS=4;MPLAPACK_LAPACK_FAST=${_fast}"
          SKIP_RETURN_CODE 77 TIMEOUT 1800)
      endforeach()
    endforeach()
  endforeach()
  function(mplapack_qr_test b _kind)
    string(TOUPPER "${b}" _B)
    set(_test ${b}_cuda_${_kind}qr_device)
    set(_exe ${_test}_test)
    add_executable(${_exe} mplapack/optimized/common/test/Rqr_gpu_device_test.cpp)
    target_compile_definitions(${_exe} PRIVATE MPLAPACK_BUILD_WITH_${_B})
    if(_kind STREQUAL "C")
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_QR_COMPLEX)
      add_test(NAME ${_test}_nosimd COMMAND ${_exe} --small --quiet)
      set_tests_properties(${_test}_nosimd PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1;MPLAPACK_BLAS_SIMD=0")
    endif()
    target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
    mplapack_configure_dd_arithmetic(${_exe})
    add_test(NAME ${_test} COMMAND ${_exe} --verbose)
    add_test(NAME ${_test}_quiet COMMAND ${_exe} --quiet)
  endfunction()

  # The dd/td/qd arithmetic of the SIMD and GPU kernels against libQD3's
  # (branch-free) operators, bit for bit.
  foreach(b dd td qd)
    if(TARGET mplapack_${b}_opt)
      add_executable(qd_ops_test "${_mplapack_opt_common}/test/Rqd_ops_test.cpp")
      target_link_libraries(qd_ops_test PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(qd_ops_test)
      add_test(NAME qd_ops COMMAND qd_ops_test)
      break()
    endif()
  endforeach()
  # dd/td/qd CUDA Rgemm.  The host variant runs the GPU code on the host and
  # needs neither CUDA nor a GPU; the device variant is skipped (77) without
  # a device.
  foreach(b dd td qd)
    if(TARGET mplapack_${b}_opt)
      string(TOUPPER "${b}" _B)
      set(_exe ${b}_cuda_Rgetrf_host_test)
      add_executable(${_exe} mplapack/optimized/common/test/Rgetrf_gpu_test.cpp)
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rgetrf_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rgetrf_host PROPERTIES TIMEOUT 1800 ENVIRONMENT "OMP_NUM_THREADS=1")
      set(_exe ${b}_cuda_Rpotrf_host_test)
      add_executable(${_exe} mplapack/optimized/common/test/Rpotrf_gpu_test.cpp)
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rpotrf_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rpotrf_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
      set(_exe ${b}_cuda_Rlapack_host_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rlapack_gpu_test.cpp")
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rlapack_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rlapack_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
      set(_exe ${b}_cuda_Rgemm_host_test)
      add_executable(${_exe}
        "${_mplapack_opt_common}/test/Rgemm_gpu_test.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${b}/cuda/Rgemm_bridge_cuda.cpp")
      target_compile_definitions(${_exe} PRIVATE RGEMM_TEST_${_B} MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rgemm_host COMMAND ${_exe})
      set(_exe ${b}_cuda_Rtrisolve_host_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rtrisolve_gpu_test.cpp"
        "${_mplapack_opt_common}/blas_cuda/Rtrisolve_bridge_cuda.cpp" ${_mplapack_tri_dispatchers})
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rtrisolve_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rtrisolve_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      set(_exe ${b}_cuda_Rtrisolve_wave_order_host_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rtrisolve_wave_order_test.cpp"
        "${_mplapack_opt_common}/blas_cuda/Rtrisolve_bridge_cuda.cpp" ${_mplapack_tri_dispatchers})
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rtrisolve_wave_order_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rtrisolve_wave_order_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      set(_exe ${b}_cuda_Rblas1_host_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rblas1_gpu_test.cpp"
        "${_mplapack_opt_common}/blas_cuda/Rblas_bridge_cuda.cpp"
        "${_mplapack_opt_common}/blas_cuda/Rblas1_bridge_cuda.cpp" ${_mplapack_blas1_dispatchers})
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rblas1_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rblas1_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      # Level 1/2/3 BLAS of common/blas_cuda, every call on the (emulated) GPU
      set(_exe ${b}_cuda_Rblas_host_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rblas_gpu_test.cpp" ${_mplapack_blas_cuda_sources})
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rblas_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rblas_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
      set(_exe ${b}_cuda_Cblas_host_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Cblas_gpu_test.cpp" ${_mplapack_blas_cuda_sources})
      target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEMM_CUDA_HOST_EMULATION)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Cblas_host COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Cblas_host PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
    endif()
    if(TARGET mplapack_${b}_opt_cuda)
      set(_exe ${b}_cuda_Rtrisolve_device_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rtrisolve_gpu_test.cpp")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rtrisolve_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rtrisolve_device PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900)
      set(_exe ${b}_cuda_Rtrisolve_wave_order_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rtrisolve_wave_order_test.cpp")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rtrisolve_wave_order COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rtrisolve_wave_order PROPERTIES SKIP_RETURN_CODE 77)
      set(_exe ${b}_cuda_Rblas1_device_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rblas1_gpu_test.cpp")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${b}_cuda_Rblas1_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rblas1_device PROPERTIES SKIP_RETURN_CODE 77)
      set(_exe ${b}_cuda_Rgetrf_device_test)
      add_executable(${_exe} mplapack/optimized/common/test/Rgetrf_gpu_device_test.cu)
      target_compile_options(${_exe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>" "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      mplapack_configure_dd_arithmetic(${_exe})
      set_target_properties(${_exe} PROPERTIES CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}" CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
      add_test(NAME ${b}_cuda_Rgetrf_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rgetrf_device PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA=0")
      foreach(_kind R C)
        mplapack_qr_test(${b} ${_kind})
      endforeach()
      set(_test ${b}_cuda_Cqr_device)
      set_tests_properties(${_test} ${_test}_quiet PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1")
      set(_test ${b}_cuda_Rqr_device)
      if(NOT b STREQUAL "dd")
        set_tests_properties(${_test} ${_test}_quiet PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1")
      else()
        set_tests_properties(${_test} ${_test}_quiet PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_DD_CUDA_NGPUS=1")
        add_executable(dd_cuda_Rsytrd_device_test mplapack/optimized/sytrd/Rsytrd_gpu_device_test.cpp)
        target_link_libraries(dd_cuda_Rsytrd_device_test PRIVATE mplapack_dd_opt_cuda CUDA::cudart)
        mplapack_configure_dd_arithmetic(dd_cuda_Rsytrd_device_test)
        add_test(NAME dd_cuda_Rsytrd_device COMMAND dd_cuda_Rsytrd_device_test)
        add_test(NAME dd_cuda_Rsytrd_device_quiet COMMAND dd_cuda_Rsytrd_device_test --quiet)
        set_tests_properties(dd_cuda_Rsytrd_device dd_cuda_Rsytrd_device_quiet PROPERTIES
          TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_DD_CUDA_NGPUS=1")
      endif()
      find_package(Threads REQUIRED)
      set(_test ${b}_cuda_eigen_drivers)
      set(_exe ${_test}_test)
      add_executable(${_exe} mplapack/optimized/common/test/eigen_cuda_driver_test.cpp)
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart Threads::Threads)
      mplapack_configure_dd_arithmetic(${_exe})
      add_test(NAME ${_test} COMMAND ${_exe})
      set_tests_properties(${_test} PROPERTIES TIMEOUT 300 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")
      foreach(_kind R C)
        set(_test ${b}_cuda_${_kind}bdsqr_device)
        set(_exe ${_test}_test)
        add_executable(${_exe} mplapack/optimized/common/test/Rbdsqr_gpu_device_test.cpp)
        if(_kind STREQUAL "C")
          target_compile_definitions(${_exe} PRIVATE MPLAPACK_BDSQR_COMPLEX)
        endif()
        target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
        mplapack_configure_dd_arithmetic(${_exe})
        add_test(NAME ${_test} COMMAND ${_exe})
        set_tests_properties(${_test} PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1")
        set(_test ${b}_cuda_${_kind}steqr_device)
        set(_exe ${_test}_test)
        add_executable(${_exe} mplapack/optimized/common/test/Rsteqr_gpu_device_test.cpp)
        if(_kind STREQUAL "C")
          target_compile_definitions(${_exe} PRIVATE MPLAPACK_STEQR_COMPLEX)
        endif()
        target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
        mplapack_configure_dd_arithmetic(${_exe})
        add_test(NAME ${_test} COMMAND ${_exe})
        set_tests_properties(${_test} PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1")
      endforeach()
      foreach(_driver Rgebrd Cgebrd)
        set(_test ${b}_cuda_${_driver}_device)
        set(_exe ${_test}_test)
        add_executable(${_exe} mplapack/optimized/gebrd/Rgebrd_gpu_device_test.cpp)
        if(_driver STREQUAL "Cgebrd")
          target_compile_definitions(${_exe} PRIVATE MPLAPACK_GEBRD_COMPLEX)
        endif()
        target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
        mplapack_configure_dd_arithmetic(${_exe})
        add_test(NAME ${_test} COMMAND ${_exe})
        add_test(NAME ${_test}_quiet COMMAND ${_exe} --quiet)
        set_tests_properties(${_test} ${_test}_quiet PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77
          ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1")
        if(_driver STREQUAL "Cgebrd")
          foreach(_mode normal quiet)
            set(_args)
            if(_mode STREQUAL "quiet")
              set(_args --quiet)
            endif()
            add_test(NAME ${_test}_scalar_${_mode} COMMAND ${_exe} ${_args})
            set_tests_properties(${_test}_scalar_${_mode} PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77
              ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1;MPLAPACK_BLAS_SIMD=0")
          endforeach()
        endif()
      endforeach()
      foreach(_driver Rsytrd Chetrd)
        if(b STREQUAL "dd" AND _driver STREQUAL "Rsytrd")
          continue() # registered above
        endif()
        set(_test ${b}_cuda_${_driver}_device)
        set(_exe ${_test}_test)
        add_executable(${_exe} mplapack/optimized/sytrd/Rsytrd_gpu_device_test.cpp)
        if(_driver STREQUAL "Chetrd")
          target_compile_definitions(${_exe} PRIVATE MPLAPACK_SYTRD_COMPLEX)
        endif()
        target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
        mplapack_configure_dd_arithmetic(${_exe})
        add_test(NAME ${_test} COMMAND ${_exe})
        add_test(NAME ${_test}_quiet COMMAND ${_exe} --quiet)
        set_tests_properties(${_test} ${_test}_quiet PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77
          ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA_NGPUS=1")
      endforeach()
      set(_exe ${b}_cuda_Rpotrf_device_test)
      add_executable(${_exe} mplapack/optimized/common/test/Rpotrf_gpu_device_test.cu)
      target_compile_options(${_exe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>" "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      mplapack_configure_dd_arithmetic(${_exe})
      set_target_properties(${_exe} PROPERTIES CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}" CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
      add_test(NAME ${b}_cuda_Rpotrf_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rpotrf_device PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_${_B}_CUDA=0")
      set(_exe ${b}_cuda_Rlapack_device_test)
      add_executable(${_exe} "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${b}/cuda/Rlapack_device_test.cu")
      # This CUDA TU also contains the host libQD3 oracle.
      target_compile_options(${_exe} PRIVATE
        "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>"
        "$<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt CUDA::cudart CUDA::cublas)
      mplapack_configure_dd_arithmetic(${_exe})
      set_target_properties(${_exe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
      add_test(NAME ${b}_cuda_Rlapack_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rlapack_device PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")
      set(_exe ${b}_cuda_Rgemm_device_test)
      add_executable(${_exe}
        "${_mplapack_opt_common}/test/Rgemm_gpu_test.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${b}/cuda/Rgemm_bridge_cuda.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${b}/cuda/Rgemm_gpu_cuda.cu")
      target_compile_definitions(${_exe} PRIVATE RGEMM_TEST_${_B})
      target_compile_options(${_exe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt CUDA::cudart CUDA::cublas)
      mplapack_configure_dd_arithmetic(${_exe})
      set_target_properties(${_exe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON)
      add_test(NAME ${b}_cuda_Rgemm_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rgemm_device PROPERTIES SKIP_RETURN_CODE 77)
      set(_exe ${b}_cuda_Rblas_device_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Rblas_gpu_test.cpp")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      add_test(NAME ${b}_cuda_Rblas_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Rblas_device PROPERTIES SKIP_RETURN_CODE 77)
      set(_exe ${b}_cuda_Cblas_device_test)
      add_executable(${_exe} "${_mplapack_opt_common}/test/Cblas_gpu_test.cpp")
      target_link_libraries(${_exe} PRIVATE mplapack_${b}_opt_cuda CUDA::cudart)
      add_test(NAME ${b}_cuda_Cblas_device COMMAND ${_exe})
      set_tests_properties(${b}_cuda_Cblas_device PROPERTIES SKIP_RETURN_CODE 77)
    endif()
  endforeach()
  if(MPLAPACK_ENABLE_MPFR_CUDA)
    # Rgemm_cuda_test.cpp checks the GPU Rgemm bit for bit against the CPU
    # Rgemm.  The host variant runs the kernels' element code on the host
    # (cu_mpfr mapped to the system MPFR) and needs no GPU; the device variant
    # is skipped when no device is present.
    # Each runs twice: default dispatch, and with every precision forced to
    # the runtime-precision (cu_mpfr) kernels.  OMP_NUM_THREADS=1 because the
    # OpenMP CPU Rgemm used as the reference creates its temporaries at the
    # worker threads' MPFR default precision.
    set(_mplapack_mpfr_cuda_dir "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/mpfr/cuda")
    add_executable(mpfr_cuda_bdsqr_device_test "${_mplapack_mpfr_cuda_dir}/test/bdsqr_device_test.cpp"
      "${_mplapack_mpfr_cuda_dir}/test/bdsqr_proxy.cpp" "${_mplapack_mpfr_cuda_dir}/test/Cbdsqr_proxy.cpp")
    target_include_directories(mpfr_cuda_bdsqr_device_test PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    target_compile_definitions(mpfr_cuda_bdsqr_device_test PRIVATE BDSQR_INSTRUMENTED)
    target_link_libraries(mpfr_cuda_bdsqr_device_test PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
    target_compile_definitions(mpfr_cuda_bdsqr_device_test PRIVATE BDSQR_TEST_INTERNAL_TRANSPORT)
    add_test(NAME mpfr_cuda_bdsqr_device COMMAND mpfr_cuda_bdsqr_device_test)
    add_test(NAME mpfr_cuda_bdsqr_default COMMAND mpfr_cuda_bdsqr_device_test default)
    add_test(NAME mpfr_cuda_bdsqr_device_window COMMAND mpfr_cuda_bdsqr_device_test)
    set_tests_properties(mpfr_cuda_bdsqr_device_window PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512;MPLAPACK_MPFR_CUDA_ROTATION_WINDOW=1")
    set_tests_properties(mpfr_cuda_bdsqr_device mpfr_cuda_bdsqr_default PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512")
    add_executable(mpfr_cuda_sytrd_device_test "${_mplapack_mpfr_cuda_dir}/test/sytrd_device_test.cpp"
      "${_mplapack_mpfr_cuda_dir}/test/sytrd_proxy.cpp")
    target_include_directories(mpfr_cuda_sytrd_device_test PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    target_link_libraries(mpfr_cuda_sytrd_device_test PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart ${CMAKE_DL_LIBS})
    add_test(NAME mpfr_cuda_sytrd_device COMMAND mpfr_cuda_sytrd_device_test)
    add_test(NAME mpfr_cuda_sytrd_device_quiet COMMAND mpfr_cuda_sytrd_device_test --quiet)
    set_tests_properties(mpfr_cuda_sytrd_device mpfr_cuda_sytrd_device_quiet PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512")
    add_executable(mpfr_cuda_org_bounds_test "${_mplapack_mpfr_cuda_dir}/test/org_bounds_test.cpp")
    add_test(NAME mpfr_cuda_org_bounds COMMAND mpfr_cuda_org_bounds_test)
    add_executable(mpfr_cuda_org_device_test "${_mplapack_mpfr_cuda_dir}/test/org_device_test.cpp")
    target_link_libraries(mpfr_cuda_org_device_test PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart ${CMAKE_DL_LIBS})
    target_link_options(mpfr_cuda_org_device_test PRIVATE "-Wl,--export-dynamic-symbol=cudaStreamSynchronize"
      "-Wl,--export-dynamic-symbol=cudaFree" "-Wl,--export-dynamic-symbol=mplapack_mpfr_org_trace"
      "-Wl,--export-dynamic-symbol=mplapack_mpfr_org_panel_trace")
    add_test(NAME mpfr_cuda_org_device COMMAND mpfr_cuda_org_device_test)
    set_tests_properties(mpfr_cuda_org_device PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512")
    add_executable(mpfr_cuda_gebrd_device_test "${_mplapack_mpfr_cuda_dir}/test/gebrd_device_test.cpp")
    target_include_directories(mpfr_cuda_gebrd_device_test PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    target_link_libraries(mpfr_cuda_gebrd_device_test PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart ${CMAKE_DL_LIBS})
    add_test(NAME mpfr_cuda_gebrd_device COMMAND mpfr_cuda_gebrd_device_test)
    add_test(NAME mpfr_cuda_gebrd_device_quiet COMMAND mpfr_cuda_gebrd_device_test --quiet)
    add_test(NAME mpfr_cuda_gebrd_device_threshold COMMAND mpfr_cuda_gebrd_device_test --threshold)
    set_tests_properties(mpfr_cuda_gebrd_device mpfr_cuda_gebrd_device_quiet mpfr_cuda_gebrd_device_threshold PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512")
    target_link_options(mpfr_cuda_gebrd_device_test PRIVATE "-Wl,--export-dynamic-symbol=mplapack_mpfr_gebrd_pending")
    foreach(_red sytrd gebrd org)
      set(_test mpfr_cuda_${_red}_device)
      target_link_options(${_test}_test PRIVATE "-Wl,--export-dynamic-symbol=cudaMemcpy" "-Wl,--export-dynamic-symbol=cudaMemcpy2D"
        "-Wl,--export-dynamic-symbol=cudaFree" "-Wl,--export-dynamic-symbol=cudaStreamSynchronize")
      add_test(NAME ${_test}_omp COMMAND ${_test}_test)
      set_tests_properties(${_test}_omp PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=4;MPFRXX_DEFAULT_PRECISION_BITS=512")
    endforeach()
    add_executable(mpfr_cuda_steqr_device_test "${_mplapack_mpfr_cuda_dir}/test/steqr_device_test.cpp")
    target_link_libraries(mpfr_cuda_steqr_device_test PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
    target_compile_definitions(mpfr_cuda_steqr_device_test PRIVATE STEQR_TEST_INTERNAL_TRANSPORT)
    target_include_directories(mpfr_cuda_steqr_device_test PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    get_target_property(_mpfr_cuda_type mplapack_mpfr_opt_cuda TYPE)
    if(_mpfr_cuda_type STREQUAL "SHARED_LIBRARY")
      # The transport factories are hidden in the shared library.
      foreach(_test mpfr_cuda_steqr_device_test mpfr_cuda_bdsqr_device_test)
        target_sources(${_test} PRIVATE "${_mplapack_mpfr_cuda_dir}/steqr_device_cuda.cu")
        target_compile_options(${_test} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_test} PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
          CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}" CUDA_SEPARABLE_COMPILATION ON)
      endforeach()
    endif()
    add_test(NAME mpfr_cuda_steqr_device COMMAND mpfr_cuda_steqr_device_test)
    add_test(NAME mpfr_cuda_steqr_device_window COMMAND mpfr_cuda_steqr_device_test)
    set_tests_properties(mpfr_cuda_steqr_device_window PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1800
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512;MPLAPACK_MPFR_CUDA_ROTATION_WINDOW=1")
    add_test(NAME mpfr_cuda_steqr_device_global COMMAND mpfr_cuda_steqr_device_test)
    set_tests_properties(mpfr_cuda_steqr_device_global PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1800
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512;MPLAPACK_MPFR_CUDA_ROTATION_WINDOW=0")
    add_test(NAME mpfr_cuda_steqr_device_disabled COMMAND mpfr_cuda_steqr_device_test disabled)
    add_test(NAME mpfr_cuda_steqr_device_minimum COMMAND mpfr_cuda_steqr_device_test minimum)
    set_tests_properties(mpfr_cuda_steqr_device mpfr_cuda_steqr_device_disabled mpfr_cuda_steqr_device_minimum
      PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1800
      ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512")
    add_executable(mpfr_cpu_Rfactor_bench "${_mplapack_mpfr_cuda_dir}/test/Rfactor_bench.cpp")
    target_compile_definitions(mpfr_cpu_Rfactor_bench PRIVATE MPLAPACK_FACTOR_BENCH_CPU_ONLY)
    target_link_libraries(mpfr_cpu_Rfactor_bench PRIVATE mplapack_mpfr_opt)
    add_executable(mpfr_cuda_Rfactor_bench "${_mplapack_mpfr_cuda_dir}/test/Rfactor_bench.cpp")
    target_link_libraries(mpfr_cuda_Rfactor_bench PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
    add_executable(mpfr_cpu_Cfactor_bench "${_mplapack_mpfr_cuda_dir}/test/Cfactor_bench.cpp")
    target_compile_definitions(mpfr_cpu_Cfactor_bench PRIVATE MPLAPACK_FACTOR_BENCH_CPU_ONLY)
    target_link_libraries(mpfr_cpu_Cfactor_bench PRIVATE mplapack_mpfr_opt)
    add_executable(mpfr_cuda_Cfactor_bench "${_mplapack_mpfr_cuda_dir}/test/Cfactor_bench.cpp")
    target_link_libraries(mpfr_cuda_Cfactor_bench PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
    add_executable(mpfr_cuda_Rfactor_panel_bench
      "${_mplapack_mpfr_cuda_dir}/test/Rfactor_panel_bench.cpp"
      "${_mplapack_mpfr_cuda_dir}/Rfactor_device_cuda.cu"
      "${_mplapack_mpfr_cuda_dir}/Rfactor_rt_cuda.cu")
    target_include_directories(mpfr_cuda_Rfactor_panel_bench PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    target_link_libraries(mpfr_cuda_Rfactor_panel_bench PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
    target_compile_options(mpfr_cuda_Rfactor_panel_bench PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
    set_target_properties(mpfr_cuda_Rfactor_panel_bench PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
      CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON
      CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
    if(_mplapack_mpc_cuda_bundled)
      add_dependencies(mpfr_cuda_Rfactor_panel_bench mpc_cuda_bundled)
    endif()
    add_executable(mpfr_cuda_Cfactor_panel_bench
      "${_mplapack_mpfr_cuda_dir}/test/Cfactor_panel_bench.cpp"
      "${_mplapack_mpfr_cuda_dir}/Cfactor_device_cuda.cu"
      "${_mplapack_mpfr_cuda_dir}/Cfactor_rt_cuda.cu"
      "${_mplapack_mpfr_cuda_dir}/test/Cfactor_device_globals.cu")
    target_include_directories(mpfr_cuda_Cfactor_panel_bench PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    target_link_libraries(mpfr_cuda_Cfactor_panel_bench PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
    target_compile_options(mpfr_cuda_Cfactor_panel_bench PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
    set_target_properties(mpfr_cuda_Cfactor_panel_bench PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
      CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON
      CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
    if(_mplapack_mpc_cuda_bundled)
      add_dependencies(mpfr_cuda_Cfactor_panel_bench mpc_cuda_bundled)
    endif()
    if(UNIX AND NOT APPLE)
      foreach(_factor_bench mpfr_cpu_Rfactor_bench mpfr_cuda_Rfactor_bench mpfr_cuda_Rfactor_panel_bench mpfr_cpu_Cfactor_bench mpfr_cuda_Cfactor_bench mpfr_cuda_Cfactor_panel_bench)
        target_link_options(${_factor_bench} PRIVATE "-Wl,--disable-new-dtags")
      endforeach()
    endif()
    add_executable(mpfr_cuda_Rtrsm_round_bench "${_mplapack_mpfr_cuda_dir}/test/Rtrsm_round_bench.cpp")
    target_link_libraries(mpfr_cuda_Rtrsm_round_bench PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
    add_executable(mpfr_cuda_cu_fround_bench "${_mplapack_mpfr_cuda_dir}/test/cu_fround_bench.cu")
    target_include_directories(mpfr_cuda_cu_fround_bench PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
    target_link_libraries(mpfr_cuda_cu_fround_bench PRIVATE "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
    target_compile_options(mpfr_cuda_cu_fround_bench PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
    set_target_properties(mpfr_cuda_cu_fround_bench PROPERTIES
      CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON CUDA_SEPARABLE_COMPILATION ON
      CUDA_RESOLVE_DEVICE_SYMBOLS ON CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
    if(_mplapack_mpc_cuda_bundled)
      add_dependencies(mpfr_cuda_cu_fround_bench mpc_cuda_bundled)
    endif()
    foreach(_variant host device)
      set(_fexe mpfr_cuda_Rfactor_${_variant}_test)
      if(_variant STREQUAL "host")
        set(_factor_engine_sources
          "${_mplapack_mpfr_cuda_dir}/test/Rfactor_fixed_host.cpp"
          "${_mplapack_mpfr_cuda_dir}/test/Rfactor_runtime_host.cpp")
      else()
        set(_factor_engine_sources
          "${_mplapack_mpfr_cuda_dir}/Rfactor_device_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/Rfactor_rt_cuda.cu")
      endif()
      add_executable(${_fexe}
        "${_mplapack_mpfr_cuda_dir}/test/Rfactor_cuda_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/Rfactor_bridge_cuda.cpp"
        ${_factor_engine_sources})
      target_include_directories(${_fexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_fexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      if(UNIX AND NOT APPLE)
        target_link_options(${_fexe} PRIVATE "-Wl,--disable-new-dtags")
      endif()
      if(_variant STREQUAL "host")
        target_compile_definitions(${_fexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
      else()
        target_link_libraries(${_fexe} PRIVATE "${MPLAPACK_MPC_CUDA_LIBRARY}")
        target_compile_options(${_fexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_fexe} PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
          CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON
          CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_fexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Rfactor_${_variant} COMMAND ${_fexe})
      add_test(NAME mpfr_cuda_Rfactor_${_variant}_runtime COMMAND ${_fexe})
      set_tests_properties(mpfr_cuda_Rfactor_${_variant} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")
      set_tests_properties(mpfr_cuda_Rfactor_${_variant}_runtime PROPERTIES
        SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=1")
      set(_cfexe mpfr_cuda_Cfactor_${_variant}_test)
      if(_variant STREQUAL "host")
        set(_cfactor_sources
          "${_mplapack_mpfr_cuda_dir}/test/Cfactor_fixed_host.cpp"
          "${_mplapack_mpfr_cuda_dir}/test/Cfactor_runtime_host.cpp")
      else()
        set(_cfactor_sources
          "${_mplapack_mpfr_cuda_dir}/Cfactor_device_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/Cfactor_rt_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/test/Cfactor_device_globals.cu")
      endif()
      add_executable(${_cfexe}
        "${_mplapack_mpfr_cuda_dir}/test/Cfactor_cuda_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/Cfactor_bridge_cuda.cpp" ${_cfactor_sources})
      target_include_directories(${_cfexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_cfexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      if(UNIX AND NOT APPLE)
        target_link_options(${_cfexe} PRIVATE "-Wl,--disable-new-dtags")
      endif()
      if(_variant STREQUAL "host")
        target_compile_definitions(${_cfexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
      else()
        target_link_libraries(${_cfexe} PRIVATE "${MPLAPACK_MPC_CUDA_LIBRARY}")
        target_compile_options(${_cfexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_cfexe} PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
          CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON
          CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_cfexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Cfactor_${_variant} COMMAND ${_cfexe})
      add_test(NAME mpfr_cuda_Cfactor_${_variant}_runtime COMMAND ${_cfexe})
      set_tests_properties(mpfr_cuda_Cfactor_${_variant} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")
      set_tests_properties(mpfr_cuda_Cfactor_${_variant}_runtime PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=1")
      set(_invexe mpfr_cuda_inverse_${_variant}_test)
      if(_variant STREQUAL "host")
        set(_inverse_sources "${_mplapack_mpfr_cuda_dir}/test/Rinverse_fixed_host.cpp"
          "${_mplapack_mpfr_cuda_dir}/test/Rinverse_runtime_host.cpp"
          "${_mplapack_mpfr_cuda_dir}/test/Rinverse_dynamic_host.cpp")
      else()
        set(_inverse_sources "${_mplapack_mpfr_cuda_dir}/Rinverse_device_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/Rinverse_rt_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/Rinverse_dynamic_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/test/Cfactor_device_globals.cu")
      endif()
      add_executable(${_invexe} "${_mplapack_mpfr_cuda_dir}/test/Rinverse_cuda_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/Rinverse_bridge_cuda.cpp" ${_inverse_sources})
      target_include_directories(${_invexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_invexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      if(UNIX AND NOT APPLE)
        target_link_options(${_invexe} PRIVATE "-Wl,--disable-new-dtags")
      endif()
      if(_variant STREQUAL "host")
        target_compile_definitions(${_invexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
      else()
        target_link_libraries(${_invexe} PRIVATE "${MPLAPACK_MPC_CUDA_LIBRARY}")
        target_compile_options(${_invexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_invexe} PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
          CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON
          CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_invexe} mpc_cuda_bundled)
      endif()
      set(_triexe mpfr_cuda_Rtrisolve_${_variant}_test)
      if(_variant STREQUAL "host")
        add_executable(${_triexe} "${_mplapack_opt_common}/test/Rtrisolve_gpu_test.cpp"
          "${_mplapack_mpfr_cuda_dir}/Rinverse_bridge_cuda.cpp" ${_inverse_sources} ${_mplapack_tri_dispatchers})
        target_compile_definitions(${_triexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
        target_include_directories(${_triexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
        target_link_libraries(${_triexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        add_executable(${_triexe} "${_mplapack_opt_common}/test/Rtrisolve_gpu_test.cpp")
        target_link_libraries(${_triexe} PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
      endif()
      if(UNIX AND NOT APPLE)
        target_link_options(${_triexe} PRIVATE "-Wl,--disable-new-dtags")
      endif()
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_triexe} mpc_cuda_bundled)
      endif()
      foreach(_prec 512 200)
        add_test(NAME mpfr_cuda_Rtrisolve_${_variant}_${_prec} COMMAND ${_triexe})
        set_tests_properties(mpfr_cuda_Rtrisolve_${_variant}_${_prec} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900
          ENVIRONMENT "OMP_NUM_THREADS=4;MPFRXX_DEFAULT_PRECISION_BITS=${_prec}")
      endforeach()
      set(_waveexe mpfr_cuda_Rtrisolve_wave_${_variant}_test)
      if(_variant STREQUAL "host")
        add_executable(${_waveexe} "${_mplapack_opt_common}/test/Rtrisolve_wave_order_test.cpp"
          "${_mplapack_mpfr_cuda_dir}/Rinverse_bridge_cuda.cpp" ${_inverse_sources} ${_mplapack_tri_dispatchers})
        target_compile_definitions(${_waveexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
        target_include_directories(${_waveexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
        target_link_libraries(${_waveexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        add_executable(${_waveexe} "${_mplapack_opt_common}/test/Rtrisolve_wave_order_test.cpp")
        target_link_libraries(${_waveexe} PRIVATE mplapack_mpfr_opt_cuda CUDA::cudart)
      endif()
      if(UNIX AND NOT APPLE)
        target_link_options(${_waveexe} PRIVATE "-Wl,--disable-new-dtags")
      endif()
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_waveexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Rtrisolve_wave_${_variant} COMMAND ${_waveexe})
      set_tests_properties(mpfr_cuda_Rtrisolve_wave_${_variant} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=4;MPFRXX_DEFAULT_PRECISION_BITS=512")
      set(_blas1exe mpfr_cuda_Rblas1_${_variant}_test)
      add_executable(${_blas1exe} "${_mplapack_opt_common}/test/Rblas1_gpu_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/Rinverse_bridge_cuda.cpp" ${_inverse_sources} ${_mplapack_blas1_dispatchers})
      target_include_directories(${_blas1exe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_blas1exe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      if(UNIX AND NOT APPLE)
        target_link_options(${_blas1exe} PRIVATE "-Wl,--disable-new-dtags")
      endif()
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_blas1exe} mpc_cuda_bundled)
      endif()
      if(_variant STREQUAL "host")
        target_compile_definitions(${_blas1exe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
      else()
        target_link_libraries(${_blas1exe} PRIVATE "${MPLAPACK_MPC_CUDA_LIBRARY}")
        target_compile_options(${_blas1exe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_blas1exe} PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
          CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      foreach(_prec 4097 8192)
        add_test(NAME mpfr_cuda_Rblas1_${_variant}_${_prec} COMMAND ${_blas1exe})
        set_tests_properties(mpfr_cuda_Rblas1_${_variant}_${_prec} PROPERTIES SKIP_RETURN_CODE 77
          ENVIRONMENT "OMP_NUM_THREADS=4;MPFRXX_DEFAULT_PRECISION_BITS=${_prec}")
      endforeach()
      foreach(_prec 512 200)
        add_test(NAME mpfr_cuda_Rblas1_${_variant}_${_prec} COMMAND ${_blas1exe})
        set_tests_properties(mpfr_cuda_Rblas1_${_variant}_${_prec} PROPERTIES SKIP_RETURN_CODE 77
          ENVIRONMENT "OMP_NUM_THREADS=4;MPFRXX_DEFAULT_PRECISION_BITS=${_prec}")
        add_test(NAME mpfr_cuda_inverse_${_variant}_${_prec} COMMAND ${_invexe})
        set_tests_properties(mpfr_cuda_inverse_${_variant}_${_prec} PROPERTIES SKIP_RETURN_CODE 77
          ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=${_prec};MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=0")
      endforeach()
      add_test(NAME mpfr_cuda_inverse_${_variant}_large_real COMMAND ${_invexe} --real-blocked)
      set_tests_properties(mpfr_cuda_inverse_${_variant}_large_real PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=8192")
      add_test(NAME mpfr_cuda_inverse_${_variant}_larger_real COMMAND ${_invexe} --real-small)
      set_tests_properties(mpfr_cuda_inverse_${_variant}_larger_real PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=16384")
      add_test(NAME mpfr_cuda_inverse_${_variant}_forced COMMAND ${_invexe})
      set_tests_properties(mpfr_cuda_inverse_${_variant}_forced PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=1;MPFRXX_DEFAULT_PRECISION_BITS=512;MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=1")
      set(_zeroexe mpfr_cuda_cu_fzero_${_variant}_test)
      if(_variant STREQUAL "host")
        add_executable(${_zeroexe} "${_mplapack_mpfr_cuda_dir}/test/cu_fzero_test.cpp")
      else()
        add_executable(${_zeroexe} "${_mplapack_mpfr_cuda_dir}/test/cu_fzero_device_test.cu")
        target_link_libraries(${_zeroexe} PRIVATE CUDA::cudart)
        target_compile_options(${_zeroexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_zeroexe} PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED ON CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      target_include_directories(${_zeroexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_zeroexe} PRIVATE mplapack_mpfr_opt)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_zeroexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_cu_fzero_${_variant} COMMAND ${_zeroexe})
      set_tests_properties(mpfr_cuda_cu_fzero_${_variant} PROPERTIES SKIP_RETURN_CODE 77)
      set(_faexe mpfr_cuda_cu_farith_${_variant}_test)
      if(_variant STREQUAL "host")
        add_executable(${_faexe} "${_mplapack_mpfr_cuda_dir}/test/cu_farith_test.cpp")
      else()
        add_executable(${_faexe} "${_mplapack_mpfr_cuda_dir}/test/cu_farith_device_test.cu")
        target_link_libraries(${_faexe} PRIVATE CUDA::cudart)
        target_compile_options(${_faexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_faexe} PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED ON CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      target_include_directories(${_faexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_faexe} PRIVATE mplapack_mpfr_opt)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_faexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_cu_farith_${_variant} COMMAND ${_faexe})
      set_tests_properties(mpfr_cuda_cu_farith_${_variant} PROPERTIES SKIP_RETURN_CODE 77)
      set(_roundexe mpfr_cuda_cu_fround_${_variant}_test)
      if(_variant STREQUAL "host")
        add_executable(${_roundexe} "${_mplapack_mpfr_cuda_dir}/test/cu_fround_test.cpp")
      else()
        add_executable(${_roundexe} "${_mplapack_mpfr_cuda_dir}/test/cu_fround_device_test.cu")
        target_link_libraries(${_roundexe} PRIVATE CUDA::cudart)
        target_compile_options(${_roundexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
        set_target_properties(${_roundexe} PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED ON CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}")
      endif()
      target_include_directories(${_roundexe} PRIVATE "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}")
      target_link_libraries(${_roundexe} PRIVATE mplapack_mpfr_opt)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_roundexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_cu_fround_${_variant} COMMAND ${_roundexe})
      set_tests_properties(mpfr_cuda_cu_fround_${_variant} PROPERTIES SKIP_RETURN_CODE 77)
      if(_variant STREQUAL "host")
        set(_fixed "${_mplapack_mpfr_cuda_dir}/Rgemm_host_cuda.cpp")
      else()
        set(_fixed "${_mplapack_mpfr_cuda_dir}/Rgemm_device_cuda.cu")
      endif()
      set(_exe mpfr_cuda_Rgemm_${_variant}_test)
      add_executable(${_exe}
        "${_mplapack_mpfr_cuda_dir}/test/Rgemm_cuda_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_bridge_cuda.cpp"
        "${_fixed}"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.cu")
      if(_variant STREQUAL "host")
        target_compile_definitions(${_exe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
      endif()
      target_include_directories(${_exe} PRIVATE
        "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}" "${_mplapack_mpfr_cuda_dir}")
      target_compile_options(${_exe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
      if(_variant STREQUAL "host")
        target_link_libraries(${_exe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        target_link_libraries(${_exe} PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
      endif()
      set_target_properties(${_exe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION ON
        CUDA_RESOLVE_DEVICE_SYMBOLS ON)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_exe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Rgemm_${_variant} COMMAND ${_exe})
      add_test(NAME mpfr_cuda_Rgemm_${_variant}_runtime COMMAND ${_exe})
      set_tests_properties(mpfr_cuda_Rgemm_${_variant} PROPERTIES
        SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")
      set_tests_properties(mpfr_cuda_Rgemm_${_variant}_runtime PROPERTIES
        SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=1;MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=1")

      # Winograd (Strassen) path: exact on integers, bounded on reals, and
      # the GPU backend equal to the host one.
      set(_wexe mpfr_cuda_Rgemm_winograd_${_variant}_test)
      add_executable(${_wexe}
        "${_mplapack_mpfr_cuda_dir}/test/Rgemm_winograd_cuda_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_bridge_cuda.cpp"
        "${_fixed}"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.cu")
      if(_variant STREQUAL "host")
        target_compile_definitions(${_wexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
        target_link_libraries(${_wexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        target_link_libraries(${_wexe} PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
      endif()
      target_include_directories(${_wexe} PRIVATE
        "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}" "${_mplapack_mpfr_cuda_dir}")
      target_compile_options(${_wexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
      set_target_properties(${_wexe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION ON
        CUDA_RESOLVE_DEVICE_SYMBOLS ON)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_wexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Rgemm_winograd_${_variant} COMMAND ${_wexe})
      set_tests_properties(mpfr_cuda_Rgemm_winograd_${_variant} PROPERTIES
        SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=1")

      # Level 3 (Rsyrk, Rsyr2k, Rsymm, Rtrmm, Rtrsm): bit for bit against the
      # reference implementation, on both engines.
      set(_l3exe mpfr_cuda_blas3_${_variant}_test)
      add_executable(${_l3exe}
        "${_mplapack_mpfr_cuda_dir}/test/blas3_cuda_test.cpp"
        "${_mplapack_mpfr_cuda_dir}/blas3_bridge_cuda.cpp"
        "${_mplapack_mpfr_cuda_dir}/blas3_device_cuda.cu"
        "${_fixed}"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.cu")
      if(_variant STREQUAL "host")
        target_compile_definitions(${_l3exe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
        target_link_libraries(${_l3exe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        target_link_libraries(${_l3exe} PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
      endif()
      target_include_directories(${_l3exe} PRIVATE
        "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}" "${_mplapack_mpfr_cuda_dir}")
      target_compile_options(${_l3exe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
      set_target_properties(${_l3exe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION ON
        CUDA_RESOLVE_DEVICE_SYMBOLS ON)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_l3exe} mpc_cuda_bundled)
      endif()
      # Level 1/2/3 through the dispatchers, every call on the GPU
      # (common/test/Rblas_gpu_test.cpp, cu_mpfr engine).
      set(_bexe mpfr_cuda_Rblas_${_variant}_test)
      add_executable(${_bexe}
        "${_mplapack_opt_common}/test/Rblas_gpu_test.cpp"
        ${_mplapack_mpfr_cuda_l3}
        "${_mplapack_mpfr_cuda_dir}/blas3_bridge_cuda.cpp"
        "${_mplapack_mpfr_cuda_dir}/blas3_device_cuda.cu"
        "${_fixed}"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.cu")
      if(_variant STREQUAL "host")
        target_compile_definitions(${_bexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION)
        target_link_libraries(${_bexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        target_link_libraries(${_bexe} PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
      endif()
      target_include_directories(${_bexe} PRIVATE
        "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}" "${_mplapack_mpfr_cuda_dir}")
      target_compile_options(${_bexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
      set_target_properties(${_bexe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION ON
        CUDA_RESOLVE_DEVICE_SYMBOLS ON)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_bexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Rblas_${_variant} COMMAND ${_bexe})
      set_tests_properties(mpfr_cuda_Rblas_${_variant} PROPERTIES SKIP_RETURN_CODE 77)

      # Complex Level 1/2/3 (and Rgemmtr) through the dispatchers, every
      # call on the GPU (common/test/Cblas_gpu_test.cpp, cu_freal engine).
      set(_cexe mpfr_cuda_Cblas_${_variant}_test)
      if(_variant STREQUAL "host")
        set(_cblas_inverse_sources ${_inverse_sources})
      else()
        set(_cblas_inverse_sources
          "${_mplapack_mpfr_cuda_dir}/Rinverse_device_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/Rinverse_rt_cuda.cu"
          "${_mplapack_mpfr_cuda_dir}/Rinverse_dynamic_cuda.cu")
      endif()
      add_executable(${_cexe}
        "${_mplapack_opt_common}/test/Cblas_gpu_test.cpp"
        ${_mplapack_mpfr_cuda_cblas}
        "${_mplapack_mpfr_cuda_dir}/Cblas_mpfr_bridge_cuda.cpp"
        ${_mplapack_mpfr_cuda_cblas_device}
        # The dispatcher set includes goal-11 BLAS1 and triangular solves.
        # Compile their implementation with this target's host/device mode;
        # do not link a GPU library into the host-emulation test.
        "${_mplapack_mpfr_cuda_dir}/Rinverse_bridge_cuda.cpp"
        ${_cblas_inverse_sources}
        "${_fixed}"
        "${_mplapack_mpfr_cuda_dir}/Rgemm_rt_cuda.cu")
      if(_variant STREQUAL "host")
        target_compile_definitions(${_cexe} PRIVATE MPLAPACK_MPFR_CUDA_HOST_EMULATION MPLAPACK_CBLAS_PROVIDES_RT_GLOBALS)
        target_link_libraries(${_cexe} PRIVATE mplapack_mpfr_opt CUDA::cudart)
      else()
        target_link_libraries(${_cexe} PRIVATE mplapack_mpfr_opt "${MPLAPACK_MPC_CUDA_LIBRARY}" CUDA::cudart)
        # These device tests compile the MPFR bridges outside the CUDA library.
        foreach(_bridge_test ${_fexe} ${_cfexe} ${_invexe} ${_blas1exe} ${_cexe})
          mplapack_cuda_dispatch_sources(${_bridge_test})
        endforeach()
      endif()
      if(MPLAPACK_MPFR_CUDA_RT_LARGE)
        target_compile_definitions(${_cexe} PRIVATE MPLAPACK_MPFR_CUDA_RT_LARGE)
      endif()
      target_include_directories(${_cexe} PRIVATE
        "${MPLAPACK_MPC_CUDA_INCLUDE_DIR}" "${_mplapack_mpfr_cuda_dir}")
      target_compile_options(${_cexe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-fmad=false>")
      set_target_properties(${_cexe} PROPERTIES
        CUDA_ARCHITECTURES "${MPLAPACK_CUDA_ARCHITECTURES}"
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION ON
        CUDA_RESOLVE_DEVICE_SYMBOLS ON)
      if(_mplapack_mpc_cuda_bundled)
        add_dependencies(${_cexe} mpc_cuda_bundled)
      endif()
      add_test(NAME mpfr_cuda_Cblas_${_variant} COMMAND ${_cexe})
      set_tests_properties(mpfr_cuda_Cblas_${_variant} PROPERTIES SKIP_RETURN_CODE 77)
      # the cu_freal engine (the test forces the runtime one otherwise)
      add_test(NAME mpfr_cuda_Cblas_${_variant}_fixed COMMAND ${_cexe})
      set_tests_properties(mpfr_cuda_Cblas_${_variant}_fixed PROPERTIES
        SKIP_RETURN_CODE 77 ENVIRONMENT "MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=0")

      add_test(NAME mpfr_cuda_blas3_${_variant} COMMAND ${_l3exe})
      add_test(NAME mpfr_cuda_blas3_${_variant}_runtime COMMAND ${_l3exe})
      set_tests_properties(mpfr_cuda_blas3_${_variant} PROPERTIES SKIP_RETURN_CODE 77)
      set_tests_properties(mpfr_cuda_blas3_${_variant}_runtime PROPERTIES
        SKIP_RETURN_CODE 77 ENVIRONMENT "MPLAPACK_MPFR_CUDA_FORCE_RUNTIME=1")
    endforeach()
  endif()
  add_subdirectory(mplapack/test)
  add_subdirectory(mplapack/test/compare)
  add_subdirectory(cmake/tests)
endif()
# Calibration uses public CUDA libraries, not the optional OpenBLAS benchmarks.
foreach(_b dd td qd)
  if(TARGET mplapack_${_b}_opt_cuda)
    add_executable(calibrate_${_b} benchmark/calibrate.cpp)
    target_compile_definitions(calibrate_${_b} PRIVATE CALIB_VERSION="${PROJECT_VERSION}")
    target_link_libraries(calibrate_${_b} PRIVATE mplapack_${_b}_opt_cuda CUDA::cudart)
    if(TARGET OpenMP::OpenMP_CXX)
      target_link_libraries(calibrate_${_b} PRIVATE OpenMP::OpenMP_CXX)
    endif()
    install(TARGETS calibrate_${_b} RUNTIME DESTINATION ${CMAKE_INSTALL_LIBEXECDIR}/mplapack)
  endif()
endforeach()
if(TARGET calibrate_dd OR TARGET calibrate_td OR TARGET calibrate_qd)
  install(PROGRAMS benchmark/mplapack_cuda_calibrate DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()
if(MPLAPACK_BUILD_TESTS)
  if(TARGET mplapack_mpfr_opt)
    add_executable(Rfreal_blas_test mpblas/optimized/mpfr/test/Rfreal_blas_test.cpp)
    target_link_libraries(Rfreal_blas_test PRIVATE mplapack_mpfr_opt)
    if(TARGET OpenMP::OpenMP_CXX)
      target_link_libraries(Rfreal_blas_test PRIVATE OpenMP::OpenMP_CXX)
    endif()
    add_test(NAME mpfr_freal_blas COMMAND Rfreal_blas_test)
    foreach(_bd IN ITEMS bdsqr_cpu_test bdsqr_cpu_limit)
      add_executable(${_bd} mpblas/optimized/mpfr/test/bdsqr_cpu_test.cpp)
      target_link_libraries(${_bd} PRIVATE mplapack_mpfr_opt)
      if(TARGET OpenMP::OpenMP_CXX)
        target_link_libraries(${_bd} PRIVATE OpenMP::OpenMP_CXX)
      endif()
    endforeach()
    target_sources(bdsqr_cpu_limit PRIVATE mpblas/optimized/mpfr/openmp/Rfreal_blas_512.cpp)
    target_compile_definitions(bdsqr_cpu_limit PRIVATE BDSQR_TEST_LIMIT)
    add_test(NAME mpfr_bdsqr_cpu COMMAND bdsqr_cpu_test require)
    add_test(NAME mpfr_bdsqr_positive_info COMMAND bdsqr_cpu_limit require)
    set_tests_properties(mpfr_bdsqr_cpu mpfr_bdsqr_positive_info PROPERTIES SKIP_RETURN_CODE 77)
    add_test(NAME mpfr_bdsqr_disabled COMMAND bdsqr_cpu_test disabled)
    set_tests_properties(mpfr_bdsqr_disabled PROPERTIES ENVIRONMENT "MPLAPACK_MPFR_CPU_BDSQR=0")
    set_tests_properties(mpfr_freal_blas PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=4")
  endif()
  find_package(Python3 3.7 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME cuda_calibrate_search COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/test_calibrate.py)
    if(TARGET calibrate_dd)
      add_test(NAME dd_cuda_calibrate_smoke COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/benchmark/test_calibrate.py --gpu $<TARGET_FILE_DIR:calibrate_dd>)
      set_tests_properties(dd_cuda_calibrate_smoke PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 100 RUN_SERIAL TRUE)
    endif()
  endif()
endif()
if(MPLAPACK_BUILD_BENCHMARKS)
  add_subdirectory(benchmark)
endif()

# -----------------------------------------------------------------------------
# Install + export
# -----------------------------------------------------------------------------
include(cmake/MplapackMpfrStackTests.cmake)
include(cmake/MplapackInstall.cmake)

# -----------------------------------------------------------------------------
# Packaging (source tarball; the `make dist` equivalent) — only when this is the
# top-level project, so a parent FetchContent build does not inherit our CPack.
# -----------------------------------------------------------------------------
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  include(cmake/MplapackPackage.cmake)
endif()
