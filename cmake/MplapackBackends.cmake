# MplapackBackends.cmake
#
# Defines the base and optimized self-contained backend libraries. Source lists
# (MPBLAS_SOURCES, MPLAPACK_SOURCES) and shared include directories are set by
# the top-level CMakeLists before this file is included.

function(mplapack_cuda_dispatch_sources target)
  target_sources(${target} PRIVATE mplapack/optimized/common/cuda_attempt.cpp
                                   mplapack/optimized/common/cuda_threads.cpp)
  target_compile_definitions(${target} PRIVATE MPLAPACK_CUDA_THREAD_HELPER)
  if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(${target} PRIVATE OpenMP::OpenMP_CXX)
  endif()
endfunction()

function(mplapack_configure_backend_target target macro)
  target_compile_features(${target} PUBLIC cxx_std_17)
  set_target_properties(${target} PROPERTIES
    CXX_STANDARD ${MPLAPACK_CXX_STANDARD}
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS ${MPLAPACK_CXX_EXTENSIONS}
    VERSION ${MPLAPACK_LIB_VERSION}
    SOVERSION ${MPLAPACK_LIB_SOVERSION}
    WINDOWS_EXPORT_ALL_SYMBOLS ON)
  target_compile_definitions(${target} PUBLIC ${macro})
  target_include_directories(${target} PUBLIC
    "$<BUILD_INTERFACE:${MPLAPACK_INCLUDE_BUILD_DIRS}>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/mplapack>")

  if(target MATCHES "^mplapack_(dd|td|qd|mpfr)_opt_cuda$")
    mplapack_cuda_dispatch_sources(${target})
  elseif(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(${target} PRIVATE OpenMP::OpenMP_CXX)
  endif()
endfunction()

# DD arithmetic is only correct when contraction is disabled.  Keep this a
# PUBLIC usage requirement so every downstream C++ translation unit using the
# header-defined dd_real operations receives the same correctness flag.
function(mplapack_configure_dd_arithmetic target)
  if(MPLAPACK_HAS_FP_CONTRACT_OFF)
    target_compile_options(${target} PUBLIC
      $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)
  endif()
  # Intel's default fp-model also reassociates; DD_CXXFLAGS in configure.ac
  # carries -fp-model strict for the same reason.
  if(CMAKE_CXX_COMPILER_ID MATCHES "^Intel")
    target_compile_options(${target} PUBLIC
      $<$<COMPILE_LANGUAGE:CXX>:-fp-model=strict>)
  endif()
endfunction()

# Apply the build traits that backends.txt lists for a backend to one of its
# library targets.
function(mplapack_configure_backend_traits target backend)
  foreach(_trait IN LISTS MPLAPACK_BACKEND_${backend}_TRAITS)
    if(_trait STREQUAL "gmp")
      target_include_directories(${target} PUBLIC
          "$<BUILD_INTERFACE:${MPLAPACK_GMPFRXX_MKII_ROOT}/include>")
      target_link_libraries(${target} PUBLIC GMP::GMP)
    elseif(_trait STREQUAL "mpfr")
      target_include_directories(${target} PUBLIC
          "$<BUILD_INTERFACE:${MPLAPACK_GMPFRXX_MKII_ROOT}/include>")
      target_link_libraries(${target} PUBLIC MPC::MPC MPFR::MPFR GMP::GMP)
    elseif(_trait STREQUAL "qd")
      target_link_libraries(${target} PUBLIC QD::QD)
    elseif(_trait STREQUAL "nofma")
      mplapack_configure_dd_arithmetic(${target})
    elseif(_trait STREQUAL "binary128libs")
      if(MPLAPACK_BINARY128_EXTRA_LIBS)
        target_link_libraries(${target} PUBLIC ${MPLAPACK_BINARY128_EXTRA_LIBS})
      endif()
    endif()
  endforeach()
endfunction()

function(mplapack_add_backend backend macro)
  set(_target mplapack_${backend})
  add_library(${_target} ${MPBLAS_SOURCES} ${MPLAPACK_SOURCES})
  add_library(mplapack::${_target} ALIAS ${_target})
  mplapack_configure_backend_target(${_target} ${macro})
endfunction()

# Remove base sources whose basename is provided by a public override. Helper
# implementations keep suffixes such as _ref and _omp and never shadow.
function(mplapack_shadow_sources out base_list override_list)
  set(_shadow_stems "")
  foreach(_override IN LISTS ${override_list})
    get_filename_component(_stem "${_override}" NAME_WE)
    if(NOT _stem MATCHES "(_ref|_omp|_cuda|_opencl)$")
      list(APPEND _shadow_stems "${_stem}")
    endif()
  endforeach()

  set(_result "")
  foreach(_base IN LISTS ${base_list})
    get_filename_component(_stem "${_base}" NAME_WE)
    if(NOT _stem IN_LIST _shadow_stems)
      list(APPEND _result "${_base}")
    endif()
  endforeach()
  set(${out} "${_result}" PARENT_SCOPE)
endfunction()

function(mplapack_add_opt_backend backend)
  mplapack_collect_opt_backend_sources(
    ${backend}
    _mpblas_reference_sources
    _mpblas_opt_sources
    _mplapack_reference_sources
    _mplapack_opt_sources)

  set(_target mplapack_${backend}_opt)
  add_library(${_target}
    ${_mpblas_reference_sources}
    ${_mpblas_opt_sources}
    ${_mplapack_reference_sources}
    ${_mplapack_opt_sources})
  add_library(mplapack::${_target} ALIAS ${_target})
  string(TOUPPER "${backend}" _backend_upper)
  mplapack_configure_backend_target(
    ${_target} MPLAPACK_BUILD_WITH_${_backend_upper})
endfunction()

function(mplapack_collect_opt_backend_sources
    backend
    out_mpblas_reference
    out_mpblas_opt
    out_mplapack_reference
    out_mplapack_opt)
  # CPU-only sources. Accelerator subdirectories are separate libraries.
  file(GLOB _mpblas_opt_sources CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${backend}/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/${backend}/openmp/*.cpp"
    # Lane-parallel Level 1/2/3 BLAS shared by every backend.
    "${CMAKE_CURRENT_SOURCE_DIR}/mpblas/optimized/common/blas/*.cpp")
  # Despite its helper-style name, this legacy file defines public Rgemm
  # again. The explicit autotools source lists intentionally exclude it.
  list(FILTER _mpblas_opt_sources EXCLUDE REGEX "/openmp/Rgemm_omp\\.cpp$")
  file(GLOB _mplapack_opt_sources CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/${backend}/*.cpp"
    # LAPACK routines shared by every backend (parallel, bit-identical).
    "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/common/*.cpp")
  # CUDA-only sources are added explicitly.
  list(REMOVE_ITEM _mplapack_opt_sources
    "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/common/cuda_attempt.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/common/cuda_threads.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/mplapack/optimized/common/Rqr.cpp")

  mplapack_shadow_sources(
    _mpblas_reference_sources MPBLAS_SOURCES _mpblas_opt_sources)
  mplapack_shadow_sources(
    _mplapack_reference_sources MPLAPACK_SOURCES _mplapack_opt_sources)

  set(${out_mpblas_reference} "${_mpblas_reference_sources}" PARENT_SCOPE)
  set(${out_mpblas_opt} "${_mpblas_opt_sources}" PARENT_SCOPE)
  set(${out_mplapack_reference} "${_mplapack_reference_sources}" PARENT_SCOPE)
  set(${out_mplapack_opt} "${_mplapack_opt_sources}" PARENT_SCOPE)
endfunction()

function(mplapack_add_accelerator_backend backend accelerator)
  set(_accelerator_sources ${ARGN})
  mplapack_collect_opt_backend_sources(
    ${backend}
    _unused_mpblas_reference_sources
    _mpblas_opt_sources
    _mplapack_reference_sources
    _mplapack_opt_sources)

  # Apply accelerator > optimized, then the combined higher layers > reference.
  mplapack_shadow_sources(
    _mpblas_accelerated_opt_sources _mpblas_opt_sources _accelerator_sources)
  set(_mpblas_overrides
    ${_mpblas_accelerated_opt_sources}
    ${_accelerator_sources})
  mplapack_shadow_sources(
    _mpblas_accelerated_reference_sources MPBLAS_SOURCES _mpblas_overrides)

  mplapack_shadow_sources(
    _mplapack_accelerated_opt_sources _mplapack_opt_sources _accelerator_sources)
  set(_mplapack_overrides ${_mplapack_accelerated_opt_sources} ${_accelerator_sources})
  mplapack_shadow_sources(
    _mplapack_accelerated_reference_sources _mplapack_reference_sources _mplapack_overrides)

  set(_target mplapack_${backend}_opt_${accelerator})
  add_library(${_target}
    ${_mpblas_accelerated_reference_sources}
    ${_mpblas_accelerated_opt_sources}
    ${_mplapack_accelerated_reference_sources}
    ${_mplapack_accelerated_opt_sources}
    ${_accelerator_sources})
  add_library(mplapack::${_target} ALIAS ${_target})
  string(TOUPPER "${backend}" _backend_upper)
  mplapack_configure_backend_target(
    ${_target} MPLAPACK_BUILD_WITH_${_backend_upper})
  # GPU-backed BLAS: the LAPACK look-ahead tasks are off by default
  # (mplapack/optimized/common/Rlookahead_common.h).
  target_compile_definitions(${_target} PRIVATE MPLAPACK_ACCELERATOR_LIBRARY=1)
  message(VERBOSE
    "${_target}: accelerator-shadowed source set computed from: "
    "${_accelerator_sources}")
endfunction()

function(mplapack_add_unique_symbol_post_build target)
  add_custom_command(TARGET ${target} POST_BUILD
    COMMAND ${MPLAPACK_CHECK_UNIQUE_SYMBOLS_ENV}
            "${CMAKE_CURRENT_SOURCE_DIR}/misc/check_unique_symbols.sh"
            "$<TARGET_FILE:${target}>"
    COMMENT "Checking ${target} for duplicate global symbols"
    VERBATIM)
endfunction()
