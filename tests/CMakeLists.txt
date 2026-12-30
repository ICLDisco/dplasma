#
# Copyright (c) 2009-2023 The University of Tennessee and The University
#                         of Tennessee Research Foundation.  All rights
#                         reserved.
# Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
#
if(NOT TARGET dplasma_tests_common)
  add_library(dplasma_tests_common OBJECT common.c)
  target_include_directories(dplasma_tests_common
    PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR})
#  common_timing.h flops.h)
  target_link_libraries(dplasma_tests_common
    PUBLIC
    dplasma
    $<$<BOOL:${MPI_C_FOUND}>:MPI::MPI_C>)
  add_dependencies(dplasma_tests_common dplasma_includes)
endif(NOT TARGET dplasma_tests_common)

include(RulesTestings.cmake)

set(TESTS
   # Lapack Auxiliary
   testing_zgeadd.c
   testing_zgeadd_sub.c
   testing_zprint.c
   testing_zlange.c
   testing_zlanm2.c
   # Level 3 Blas
   testing_zgemm.c
   testing_zhemm.c
   testing_zsymm.c
   testing_zherk.c
   testing_zsyrk.c
   testing_zher2k.c
   testing_zsyr2k.c
   testing_ztrmm.c
   testing_ztrsm.c
   #
   # Lapack
   #
   # Cholesky
   testing_zpotrf.c
   testing_zposv.c
   testing_ztrtri.c
   testing_zpoinv.c
   # QR/LQ
   testing_zgelqf.c
   testing_zgeqrf.c
   testing_zunmqr.c
   testing_zunmlq.c
   testing_zgeqrf_hqr.c
   testing_zgelqf_hqr.c
   testing_zunmqr_hqr.c
   testing_zunmlq_hqr.c
   testing_zgeqrf_systolic.c
   testing_zgelqf_systolic.c
   testing_zunmqr_systolic.c
   testing_zunmlq_systolic.c
   # LU
   testing_zgetrf_1d.c
   testing_zgetrf_incpiv.c
   testing_zgetrf_nopiv.c
   testing_zgetrf_ptgpanel.c
   testing_zgetrf_qrf.c
   #testing_zgesv.c
   testing_zgesv_incpiv.c
   # Extra testings
   testing_zgesvd.c
   testing_zgebrd_ge2gb.c
   testing_zgeqrf_rd.c
   testing_zhebut.c
   testing_zhbrdt.c
   testing_zheev.c
   # insert_task interface
   testing_zpotrf_dtd.c
   testing_zpotrf_dtd_untied.c
   testing_zgeqrf_dtd.c
   testing_zgeqrf_dtd_untied.c
   testing_zgetrf_incpiv_dtd.c
   testing_zgemm_dtd.c
)
if( DPLASMA_DEBUG_QR_PIVGEN )
  list(APPEND TESTS testing_zpivgen.c)
  include(TestsQRPivgen.cmake)
endif()

testings_addexec(targets "${DPLASMA_PRECISIONS}" "${TESTS}")

if(TARGET testing_dgemm)
  add_executable(testing_dlapack testing_dlapack.c)
  target_link_libraries(testing_dlapack PRIVATE dplasma_tests_common)
  list(APPEND targets testing_dlapack)
endif()

if(TARGET dplasma_scalapack AND TARGET testing_dgemm AND MPI_C_FOUND)
  add_executable(testing_scalapack testing_scalapack.c)
  # Resolve the wrapped symbols before BLACS, which may itself be ScaLAPACK.
  target_link_libraries(testing_scalapack PRIVATE dplasma_scalapack BLACS::blacs MPI::MPI_C)
  if(SCALAPACK_SUP_UNDERSCORE)
    target_compile_definitions(testing_scalapack PRIVATE SCALAPACK_SUP_UNDERSCORE)
  endif()
  list(APPEND targets testing_scalapack)
endif()

option(DPLASMA_INSTALL_TESTS OFF "Install the DPLASMA tests (in libexec)")
if(DPLASMA_INSTALL_TESTS)
  install(TARGETS ${targets}
          DESTINATION ${CMAKE_INSTALL_LIBEXECDIR}/dplasma/tests)
endif(DPLASMA_INSTALL_TESTS)

# The GEMM of zgemm_NN.jdf built with the PaRSEC PTG construction API, in double only
if("d" IN_LIST DPLASMA_PRECISIONS)
  add_executable(testing_dgemm_ptgc testing_dgemm_ptgc.c)
  add_dependencies(testing_dgemm_ptgc dplasma dplasma_includes)
  target_link_libraries(testing_dgemm_ptgc
                        PRIVATE dplasma_tests_common
                        PUBLIC dplasma
                        $<$<BOOL:${MPI_C_FOUND}>:MPI::MPI_C>)
  if( CMAKE_Fortran_COMPILER_WORKS )
    set_target_properties(testing_dgemm_ptgc PROPERTIES LINKER_LANGUAGE Fortran)
  endif()
endif()

add_executable(testing_info testing_info.c)
add_dependencies(testing_info dplasma dplasma_includes)
target_link_libraries(testing_info PUBLIC dplasma $<$<BOOL:${MPI_C_FOUND}>:MPI::MPI_C>)

# Needs no MPI and no parsec context: it asks only whether the BLAS can be
# called from several threads at once, which is how every dplasma kernel
# calls it.
find_package(Threads REQUIRED)
add_executable(testing_blas_threadsafety testing_blas_threadsafety.c)
add_dependencies(testing_blas_threadsafety dplasma dplasma_includes)
target_link_libraries(testing_blas_threadsafety PUBLIC dplasma Threads::Threads)

# Every kernel below calls the BLAS from a parsec worker thread, so a BLAS
# that cannot take concurrent calls makes every result in this suite
# meaningless -- silently, intermittently, and in a different kernel each
# run. Run that check as a fixture: ctest orders it first and holds the whole
# suite back if it fails, rather than reporting a hundred residual failures
# that all have the same cause somewhere underneath dplasma.
add_test(NAME dplasma_blas_threadsafety COMMAND testing_blas_threadsafety)
set_tests_properties(dplasma_blas_threadsafety PROPERTIES
                     FIXTURES_SETUP DPLASMA_BLAS_THREADSAFE
                     LABELS "dplasma")

# Define Testings
include(Testings.cmake)
if(TARGET testing_scalapack)
  include(ScalapackTestings.cmake)
endif()

get_property(dplasma_tests DIRECTORY PROPERTY TESTS)
list(REMOVE_ITEM dplasma_tests dplasma_blas_threadsafety)
# Append: the gpu tests already require the device probe fixture, and a plain
# set_tests_properties here would replace it rather than add to it.
foreach(dplasma_test ${dplasma_tests})
  set_property(TEST ${dplasma_test} APPEND PROPERTY
               FIXTURES_REQUIRED DPLASMA_BLAS_THREADSAFE)
endforeach()
