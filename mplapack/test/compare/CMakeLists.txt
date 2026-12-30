# The fixed-type threshold check needs neither MPFR nor reference LAPACK.
foreach(_b IN LISTS MPLAPACK_BACKENDS)
  if(TARGET mplapack_${_b} AND NOT _b MATCHES "^(mpfr|gmp)$")
    find_package(Threads REQUIRED)
    set(_exe LartgLimits_compare_${_b})
    add_executable(${_exe} common/LartgLimits.cpp)
    target_link_libraries(${_exe} PRIVATE mplapack_${_b} Threads::Threads)
    add_test(NAME compare_${_b}_LartgLimits COMMAND ${_exe})
  endif()
endforeach()

# MPLAPACK "compare" tests, ported from the autotools mplapack/test/compare
# harness.  Each common/<Routine>.test.cpp exercises one MPLAPACK routine and
# compares it against the reference Fortran LAPACK/BLAS (dgesv_ etc., declared in
# lapack.h/blas.h via F77_FUNC); it exit(1)s on a mismatch.
#
# Like mpblas/test, the support code always uses MPFR, so this directory needs
# the MPFR backend and reference BLAS + LAPACK; it is skipped otherwise.

if(NOT MPLAPACK_ENABLE_MPFR)
  message(STATUS "mplapack/test/compare: skipped (needs the MPFR backend)")
  return()
endif()
if(NOT BLAS_FOUND OR NOT LAPACK_FOUND)
  message(STATUS "mplapack/test/compare: skipped (no reference BLAS/LAPACK found)")
  return()
endif()

set(_common  "${CMAKE_CURRENT_SOURCE_DIR}/common")
set(_mptest_common "${CMAKE_SOURCE_DIR}/mpblas/test/common")

set(_mpfr_default_test_env
  "MPFRXX_DEFAULT_EMAX=32768"
  "MPFRXX_DEFAULT_EMIN=-32765")

# Shared support (same files as mpblas/test): xerbla_ for the reference library,
# the MPFR-based random/compare helpers, and the override Mxerbla which wins from
# the executable's own objects via --allow-multiple-definition.
set(_support
  "${_mptest_common}/xerbla.cpp"
  "${_mptest_common}/mplapack.test.cpp"
  "${_mptest_common}/Mxerbla.override.cpp")

file(GLOB _compare_tests CONFIGURE_DEPENDS "${_common}/*.test.cpp")

set(_backends ${MPLAPACK_BACKENDS})
foreach(_b ${_backends})
  string(TOUPPER ${_b} _B)
  if(NOT MPLAPACK_ENABLE_${_B})
    continue()
  endif()

  set(_backend_libraries mplapack_${_b})
  if(TARGET mplapack_${_b}_opt)
    list(APPEND _backend_libraries mplapack_${_b}_opt)
  endif()

  foreach(_backend_library IN LISTS _backend_libraries)
    if(_backend_library MATCHES "_opt$")
      set(_variant "${_b}_opt")
    else()
      set(_variant "${_b}")
    endif()

    foreach(_src ${_compare_tests})
      get_filename_component(_stem "${_src}" NAME_WE)
      set(_exe "${_stem}_compare_${_variant}")

      set(_extra "")
      if(_stem STREQUAL "Mutils")
        set(_extra "${_common}/ilaenv.cpp")   # Mutils.test needs the test ILAENV
      endif()

      add_executable(${_exe} "${_src}" ${_support} ${_extra})
      # Exactly one backend macro (the merged archives are linked by file path
      # below so their target macros do not leak in).
      target_compile_definitions(${_exe} PRIVATE
        MPLAPACK_BUILD_WITH_${_B} MPLAPACK_INTERNAL)
      if("nofma" IN_LIST MPLAPACK_BACKEND_${_b}_TRAITS AND MPLAPACK_HAS_FP_CONTRACT_OFF)
        target_compile_options(${_exe} PRIVATE -ffp-contract=off)
      endif()
      target_include_directories(${_exe} PRIVATE
        "${CMAKE_BINARY_DIR}/include"
        "${CMAKE_SOURCE_DIR}/include"
        "${MPLAPACK_GMPFRXX_MKII_ROOT}/include")

      set(_backend_archives "$<TARGET_FILE:${_backend_library}>")
      set(_backend_dependencies ${_backend_library})
      if(NOT _b STREQUAL "mpfr")
        list(APPEND _backend_archives "$<TARGET_FILE:mplapack_mpfr>")
        list(APPEND _backend_dependencies mplapack_mpfr)
      endif()
      target_link_libraries(${_exe} PRIVATE
        ${_backend_archives}
        MPC::MPC MPFR::MPFR         ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
      add_dependencies(${_exe} ${_backend_dependencies})
      if("qd" IN_LIST MPLAPACK_BACKEND_${_b}_TRAITS)
        target_link_libraries(${_exe} PRIVATE QD::QD)
      endif()
      if("binary128libs" IN_LIST MPLAPACK_BACKEND_${_b}_TRAITS AND MPLAPACK_BINARY128_EXTRA_LIBS)
        target_link_libraries(${_exe} PRIVATE ${MPLAPACK_BINARY128_EXTRA_LIBS})
      endif()
      if(MPLAPACK_GFORTRAN_LIBRARY)
        target_link_libraries(${_exe} PRIVATE ${MPLAPACK_GFORTRAN_LIBRARY})
      endif()
      if(TARGET OpenMP::OpenMP_CXX)
        target_link_libraries(${_exe} PRIVATE OpenMP::OpenMP_CXX)
      endif()
      if(MPLAPACK_LD_ALLOW_MULTIDEF)
        target_link_options(${_exe} PRIVATE "-Wl,--allow-multiple-definition")
      endif()
      set_target_properties(${_exe} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${_variant}")

      add_test(NAME compare_${_variant}_${_stem} COMMAND ${_exe})
      if(_b STREQUAL "mpfr")
        set_tests_properties(compare_${_variant}_${_stem} PROPERTIES
          ENVIRONMENT "${_mpfr_default_test_env}")
      endif()
    endforeach()
  endforeach()
endforeach()
