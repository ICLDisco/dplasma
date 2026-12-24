#
# Copyright (c) 2010-2024 The University of Tennessee and The University
#                         of Tennessee Research Foundation.  All rights
#                         reserved.
# Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
#
#
# A more compact representation of the DPLASMA tests. We can compose any number
# of tests, by providing the epilogue in ALL_TESTS and have the corresponding
# OPTION_** defined to the extra options necessary to run that particular flavor
# of the test.
#
set(OPTIONS_PTG_to_DTD "--;--mca;mca_pins;ptg_to_dtd")
set(DEFAULT_OPTIONS "-x;-v=5")
#set(OPTIONS "")

set(PTG2DTD "ptg2dtd")
set(PTG2DTD_OPTIONS "--;--mca;mca_pins;ptg_to_dtd")
set(OPTIONS "-x;-v=5")
#set(OPTIONS "")

# enable devices only in tests that explicitely require them
# restrict memory use for oversubscribed runners
set(DEVICE_ENV "PARSEC_MCA_device_cuda_enabled=0;PARSEC_MCA_device_hip_enabled=0;PARSEC_MCA_device_level_zero_enabled=0;PARSEC_MCA_device_cuda_memory_use=10;PARSEC_MCA_device_hip_memory_use=10;PARSEC_MCA_device_level_zero_memory_use=10")

macro(dplasma_add_test m_nameradix m_dependsradix m_types)
  foreach (m_type "${m_types}")
    set(labels "dplasma")
    if (m_type MATCHES "gpu")
      set(m_gpus "${CTEST_GPU_LAUNCHER_OPTIONS}")
      list(APPEND labels "gpu")
      set(m_fixture "dplasma_gpu_usable")
    else()
      unset(m_gpus)
      unset(m_fixture)
    endif()
    if (m_type MATCHES "shm")
      list(APPEND labels "shm")
      string(REPLACE "${PTG2DTD}_" "" m_suffix ${m_type})
      add_test(dplasma_${prec}${m_nameradix}_${m_suffix} ${SHM_TEST_CMD_LIST} ${m_gpus} ./testing_${prec}${m_nameradix} ${ARGN})
      set_tests_properties(dplasma_${prec}${m_nameradix}_${m_suffix} PROPERTIES LABELS "${labels}")
      if (NOT "" STREQUAL "${m_dependsradix}")
        set_tests_properties(dplasma_${prec}${m_nameradix}_${m_suffix} PROPERTIES DEPENDS "launcher_shm;dplasma_${prec}${m_dependsradix}_shm")
      endif()
      if (m_type MATCHES ${PTG2DTD})
        add_test(dplasma_${prec}${m_nameradix}_${PTG2DTD}_${m_suffix} ${SHM_TEST_CMD_LIST} ${m_gpus} ./testing_${prec}${m_nameradix} ${ARGN} ${PTG2DTD_OPTIONS})
        set_tests_properties(dplasma_${prec}${m_nameradix}_${PTG2DTD}_${m_suffix} PROPERTIES DEPENDS dplasma_${prec}${m_nameradix}_${m_suffix} LABELS "${labels};${PTG2DTD}")
      endif()
    endif()

    if (m_type MATCHES "mpi")
      list(APPEND labels "mpi")
      string(REGEX REPLACE ".*mpi:" "" m_procs ${m_type})
      string(REGEX REPLACE ":.*" "" m_suffix ${m_type})
      add_test(dplasma_${prec}${m_nameradix}_${m_suffix} ${MPI_TEST_CMD_LIST} ${m_procs} ${m_gpus} ./testing_${prec}${m_nameradix} ${ARGN})
      set_tests_properties(dplasma_${prec}${m_nameradix}_${m_suffix} PROPERTIES LABELS "${labels}")
      if (NOT "" STREQUAL "${m_dependsradix}")
        set_tests_properties(dplasma_${prec}${m_nameradix}_${m_suffix} PROPERTIES DEPENDS "launcher_mpi;dplasma_${prec}${m_dependsradix}_mpi")
      else()
        set_tests_properties(dplasma_${prec}${m_nameradix}_mpi PROPERTIES DEPENDS launcher_mpi)
      endif()
    endif()
    set_tests_properties(dplasma_${prec}${m_nameradix}_${m_suffix} PROPERTIES
      ENVIRONMENT "${DEVICE_ENV}" FIXTURES_REQUIRED "${m_fixture}")
  endforeach()
endmacro()

# A minimal gemm on one device, used as a canary for the whole gpu label. When
# the runner has no usable GPU kernels at all (no rocBLAS library matching the
# installed arch, driver too old, ...) this is the only device test that fails;
# the rest are reported as not run rather than each failing on its own.
macro(dplasma_add_gpu_probe m_backend)
  add_test(dplasma_${prec}gemm_gpuprobe_${m_backend}_shm
    ${SHM_TEST_CMD_LIST} ${CTEST_GPU_LAUNCHER_OPTIONS}
    ./testing_${prec}gemm -N 960 -t 320 ${OPTIONS} -g 1
    -- --mca device_${m_backend}_memory_number_of_blocks 64)
  set_tests_properties(dplasma_${prec}gemm_gpuprobe_${m_backend}_shm PROPERTIES
    LABELS "dplasma;gpu;gpuprobe"
    FIXTURES_SETUP dplasma_gpu_usable
    ENVIRONMENT "${DEVICE_ENV}")
endmacro()


# The space in the ALL_TESTS list is there to provide room for an empty
# element in the list.
set(ALL_TESTS " ;")
#set(ALL_TESTS " ;_PTG_to_DTD")
#
# Check BLAS/Lapack subroutines in shared memory
#
foreach(prec ${DPLASMA_PRECISIONS} )

  foreach(test ${ALL_TESTS})
    set(OPTIONS "${DEFAULT_OPTIONS};${OPTIONS${test}}")

    # check the control and test matrices generation (zplrnt, zplghe, zplgsy, zpltmg) in shared memory
    dplasma_add_test(print              ""      shm -N 64 -t 7 ${OPTIONS})

    # check the norms that are used in all other testings
    dplasma_add_test(lange              print   shm -M 287 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(lanm2              print   shm -M 287 -N 283 -K 97 -t 56 ${OPTIONS})
    # a view that ends in the middle of a tile, of a matrix that goes on after it
    dplasma_add_test(geadd_sub          lange   shm -M 106 -N 283 -t 56 ${OPTIONS})
    # Need to add testings on zlacpy, zlaset, zgeadd, zlascal, zger, (zlaswp?)

    # BLAS Shared memory
    dplasma_add_test(gemm               lange   shm -M 106 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(symm               lange   shm -M 106 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(trmm               lange   shm -M 106 -N 150 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(trsm               trmm    shm -M 106 -N 150 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(syrk               lange   shm -M 287 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(syr2k              lange   shm -M 287 -N 283 -K 97 -t 56 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(hemm             lange   shm -M 106 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(herk             lange   shm -M 287 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(her2k            lange   shm -M 287 -N 283 -K 97 -t 56 ${OPTIONS})
    endif()

    # Cholesky
    dplasma_add_test(potrf              trsm    shm -N 378 -t 93        ${OPTIONS})
    dplasma_add_test(posv               trsm    shm -N 378 -t 93 -K 367 ${OPTIONS})
    dplasma_add_test(trtri              potrf   shm -N 378 -t 93        ${OPTIONS})
    dplasma_add_test(poinv              potrf   shm -N 378 -t 93        ${OPTIONS})

    # QR / LQ
    dplasma_add_test(geqrf              gemm    shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(geqrf_rd           gemm    shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(gelqf              gemm    shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr            gemm    shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(unmlq            gemm    shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    else()
      dplasma_add_test(ormqr            gemm    shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(ormlq            gemm    shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    endif()

    # QR / LQ: HQR
    dplasma_add_test(geqrf_hqr          gemm    shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(gelqf_hqr          gemm    shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr_hqr        gemm   shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(unmlq_hqr        gemm   shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    else()
      dplasma_add_test(ormqr_hqr        gemm   shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(ormlq_hqr        gemm   shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    endif()

    # QR / LQ: systolic
    dplasma_add_test(geqrf_systolic     gemm shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
    dplasma_add_test(gelqf_systolic     gemm shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr_systolic   gemm shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(unmlq_systolic   gemm shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    else()
      dplasma_add_test(ormqr_systolic   gemm shm -M 487 -N 283 -K 97 -t 56 ${OPTIONS})
      dplasma_add_test(ormlq_systolic   gemm shm -M 287 -N 383 -K 97 -t 56 ${OPTIONS})
    endif()

    # LU
    dplasma_add_test(getrf_nopiv        gemm    shm -N 378 -t 93       ${OPTIONS})
    dplasma_add_test(getrf_1d           gemm    shm -N 378 -t 93       ${OPTIONS})
    dplasma_add_test(getrf_ptgpanel     gemm    shm -N 378 -t 93       ${OPTIONS})
    dplasma_add_test(getrf_incpiv       gemm    shm -N 378 -t 93 -i 17 ${OPTIONS})
    dplasma_add_test(getrf_qrf          gemm    shm -N 378 -t 93 -i 17 ${OPTIONS})
    # Four threads on one core: the threads that share a panel then finish far
    # apart, and the panel must not be used before the last one is done.
    dplasma_add_test(getrf_1d           gemm    onecore_shm -N 20 -t 2 -c 4 ${OPTIONS} -- --mca bind_map 0,0,0,0)
    dplasma_add_test(getrf_qrf          gemm    onecore_shm -N 20 -t 2 -c 4 ${OPTIONS} -- --mca bind_map 0,0,0,0)

    #dplasma_add_test(gesv_incpiv        gemm    shm -N 874 -K 367 -t 76       ${OPTIONS})
    dplasma_add_test(gesv_incpiv        gemm    shm -N 874 -K 367 -t 76 -i 23 ${OPTIONS})
  endforeach(test ${ALL_TESTS})

  # Reset the OPTIONS to default values
  set(OPTIONS "${DEFAULT_OPTIONS}")

  # The insert_task interface
  dplasma_add_test(potrf_dtd            trsm    shm -N 874 -K 367 -t 76 -i 23 ${OPTIONS})
  dplasma_add_test(geqrf_dtd            gemm    shm -N 874 -K 367 -t 76 -i 23 ${OPTIONS})
  dplasma_add_test(getrf_incpiv_dtd     gemm    shm -N 874 -K 367 -t 76 -i 23 ${OPTIONS})
  dplasma_add_test(gemm_dtd             gemm    shm -M 106 -N 283 -K 97 -t 56 ${OPTIONS})

  # GPU tests
  if(prec STREQUAL "d")
    dplasma_add_test(lapack "" shm -N 509 -t 128 ${OPTIONS})
    foreach(backend cuda hip)
      string(TOUPPER "${backend}" backend_upper)
      if(DPLASMA_HAVE_${backend_upper})
        dplasma_add_test(lapack lapack 1gpu_${backend}_shm -N 1021 -t 128 ${OPTIONS} -g 1
          -- --mca device_${backend}_memory_number_of_blocks 48)
      endif()
    endforeach()
  endif()
  if (DPLASMA_HAVE_CUDA)
    dplasma_add_gpu_probe(cuda)
    dplasma_add_test(potrf              potrf   1gpu_cuda_shm -N 3200 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(potrf              potrf   1gpu_cuda_lowmem_shm -N 3200 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 21)
    dplasma_add_test(potrf              potrf   1gpu_cuda_~knb_shm -N 1700 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(potrf              potrf   2gpu_cuda_shm -N 4600 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(gemm               gemm    1gpu_cuda_shm -N 1280 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(gemm               gemm    1gpu_cuda_~knb_shm -N 1000 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(gemm               gemm    2gpu_cuda_shm -N 1940 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    # Nothing drives the trsm device bodies directly; potrf's solve check is the
    # only thing that reaches them, and it fails on two devices while passing on
    # one. The device count is the only difference between these two, so they
    # separate the trsm bodies from potrf's use of them. M is not a tile multiple
    # and N is narrower than a tile, which is the shape potrs solves.
    dplasma_add_test(trsm               trsm    1gpu_cuda_shm -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    2gpu_cuda_shm -M 1940 -N 300 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    # The 2gpu potrf above is the only potrf whose N is not a tile multiple, and
    # the only one that fails. Same device count, N a tile multiple, to tell the
    # trailing partial tile apart from the second device.
    dplasma_add_test(potrf              potrf   2gpu_cuda_evennb_shm -N 3200 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    # What fails on two devices is potrf's solve check, not its factorization,
    # and trsm on its own is fine there. Two things separate the two cases: the
    # solve reads a matrix potrf just produced on the devices, and it solves for
    # a single column while the trsm tests above use a full tile of them. These
    # four vary one of the two at a time: posv is the factorization followed by a
    # wide solve, and the nrhs1 trsm is a narrow solve on a freshly built matrix.
    dplasma_add_test(posv               posv    1gpu_cuda_shm -N 3200 -t 320 -K 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(posv               posv    2gpu_cuda_shm -N 3200 -t 320 -K 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    1gpu_cuda_nrhs1_shm -M 3200 -N 1 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    2gpu_cuda_nrhs1_shm -M 3200 -N 1 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    # The insert_task interface on a device. Until now the dtd tests only ran on
    # the CPU chores, so the cuda and hip ones went unexercised. M, N and K are
    # deliberately not multiples of the tile size: the gemm chore takes m and n
    # separately, and with square tiles everywhere a transposed one would pass.
    dplasma_add_test(potrf_dtd          potrf_dtd 1gpu_cuda_shm -N 3200 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(gemm_dtd           gemm_dtd 1gpu_cuda_shm -M 1300 -N 970 -K 650 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    # gemm_dtd passes on one device and fails on two under mpi. Two devices
    # without mpi separates the second device from the distribution.
    dplasma_add_test(gemm_dtd           gemm_dtd 2gpu_cuda_shm -M 1300 -N 970 -K 650 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    # The hostsolve twin keeps the triangular solve on the CPU while the trailing
    # updates stay on the device, so a panel crosses the bus twice per step. That
    # is what TRSM did before it had a GPU solve, and it is the only thing here
    # that exercises those transfers. Same shape as the 1gpu trsm above, so the
    # parameter is the only difference between the two.
    dplasma_add_test(trsm               trsm    1gpu_cuda_hostsolve_shm -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096 --mca dplasma_trim_chores ztrsm:gpu)
    # QR on a device. Its trailing update (ztsmqr) needs device scratch on every
    # stream that runs it, and each stream runs many of them. M and N are not
    # tile multiples, so the partial tiles take the device path too.
    dplasma_add_test(geqrf              geqrf   1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(geqrf              geqrf   2gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(geqrf_rd           geqrf   1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    # LU with partial pivoting: the trailing GEMMs and the TRSMs of the swapped
    # rows, of the factorization and of the solve, run on the device.
    dplasma_add_test(getrf_ptgpanel     getrf_ptgpanel 1gpu_cuda_shm -N 1940 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(getrf_ptgpanel     getrf_ptgpanel 2gpu_cuda_shm -N 1940 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    # Q from QR applied or built on a device: the TS updates (ztsmqr) run there,
    # the TT updates of the hqr and systolic trees stay on the CPU.
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr            unmqr     1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(unmqr_hqr        unmqr_hqr 1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(unmqr_hqr        unmqr_hqr 2gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    else()
      dplasma_add_test(ormqr            ormqr     1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(ormqr_hqr        ormqr_hqr 1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(ormqr_hqr        ormqr_hqr 2gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    endif()
    dplasma_add_test(geqrf_hqr          geqrf_hqr 1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(geqrf_systolic     geqrf_systolic 1gpu_cuda_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    # Every panel through QR, so its TS updates and those of the solve run on the device.
    dplasma_add_test(getrf_qrf          getrf_qrf 1gpu_cuda_qronly_shm -N 1940 -t 320 --criteria=4 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    # LQ on a device: the TS updates (ztsmlq) run there, from the right in
    # GELQF and UNGLQ and from both sides in UNMLQ; the TT updates of the hqr
    # and systolic trees stay on the CPU.
    dplasma_add_test(gelqf              gelqf   1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(gelqf              gelqf   1gpu_cuda_lowmem_shm -M 1100 -N 1500 -K 97 -t 96 -i 24 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 24)
    dplasma_add_test(gelqf              gelqf   2gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmlq            unmlq     1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(unmlq_hqr        unmlq_hqr 1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(unmlq_hqr        unmlq_hqr 2gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    else()
      dplasma_add_test(ormlq            ormlq     1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(ormlq_hqr        ormlq_hqr 1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
      dplasma_add_test(ormlq_hqr        ormlq_hqr 2gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_cuda_memory_number_of_blocks 4096)
    endif()
    dplasma_add_test(gelqf_hqr          gelqf_hqr 1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
    dplasma_add_test(gelqf_systolic     gelqf_systolic 1gpu_cuda_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_cuda_memory_number_of_blocks 4096)
  endif (DPLASMA_HAVE_CUDA)
  if (DPLASMA_HAVE_HIP)
    dplasma_add_gpu_probe(hip)
    dplasma_add_test(potrf              potrf   1gpu_hip_shm -N 3200 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(potrf              potrf   1gpu_hip_lowmem_shm -N 3200 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 21)
    dplasma_add_test(potrf              potrf   1gpu_hip_~knb_shm -N 1700 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(potrf              potrf   2gpu_hip_shm -N 4600 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gemm               gemm    1gpu_hip_shm -N 1280 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gemm               gemm    1gpu_hip_~knb_shm -N 1000 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gemm               gemm    2gpu_hip_shm -N 1940 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    # See the cuda block above.
    dplasma_add_test(trsm               trsm    1gpu_hip_shm -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    2gpu_hip_shm -M 1940 -N 300 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(potrf              potrf   2gpu_hip_evennb_shm -N 3200 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(posv               posv    1gpu_hip_shm -N 3200 -t 320 -K 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(posv               posv    2gpu_hip_shm -N 3200 -t 320 -K 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    1gpu_hip_nrhs1_shm -M 3200 -N 1 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    2gpu_hip_nrhs1_shm -M 3200 -N 1 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(potrf_dtd          potrf_dtd 1gpu_hip_shm -N 3200 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gemm_dtd           gemm_dtd 1gpu_hip_shm -M 1300 -N 970 -K 650 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gemm_dtd           gemm_dtd 2gpu_hip_shm -M 1300 -N 970 -K 650 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(trsm               trsm    1gpu_hip_hostsolve_shm -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096 --mca dplasma_trim_chores ztrsm:gpu)
    dplasma_add_test(geqrf              geqrf   1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(geqrf              geqrf   2gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(geqrf_rd           geqrf   1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    # LU with partial pivoting: the trailing GEMMs and the TRSMs of the swapped
    # rows, of the factorization and of the solve, run on the device.
    dplasma_add_test(getrf_ptgpanel     getrf_ptgpanel 1gpu_hip_shm -N 1940 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(getrf_ptgpanel     getrf_ptgpanel 2gpu_hip_shm -N 1940 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    # Q from QR applied or built on a device: the TS updates (ztsmqr) run there,
    # the TT updates of the hqr and systolic trees stay on the CPU.
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr            unmqr     1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(unmqr_hqr        unmqr_hqr 1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(unmqr_hqr        unmqr_hqr 2gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    else()
      dplasma_add_test(ormqr            ormqr     1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(ormqr_hqr        ormqr_hqr 1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(ormqr_hqr        ormqr_hqr 2gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    endif()
    dplasma_add_test(geqrf_hqr          geqrf_hqr 1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(geqrf_systolic     geqrf_systolic 1gpu_hip_shm -M 1940 -N 1300 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    # Every panel through QR, so its TS updates and those of the solve run on the device.
    dplasma_add_test(getrf_qrf          getrf_qrf 1gpu_hip_qronly_shm -N 1940 -t 320 --criteria=4 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    # LQ on a device: the TS updates (ztsmlq) run there, from the right in
    # GELQF and UNGLQ and from both sides in UNMLQ; the TT updates of the hqr
    # and systolic trees stay on the CPU.
    dplasma_add_test(gelqf              gelqf   1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gelqf              gelqf   1gpu_hip_lowmem_shm -M 1100 -N 1500 -K 97 -t 96 -i 24 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 24)
    dplasma_add_test(gelqf              gelqf   2gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmlq            unmlq     1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(unmlq_hqr        unmlq_hqr 1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(unmlq_hqr        unmlq_hqr 2gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    else()
      dplasma_add_test(ormlq            ormlq     1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(ormlq_hqr        ormlq_hqr 1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
      dplasma_add_test(ormlq_hqr        ormlq_hqr 2gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 2 -- --mca device_hip_memory_number_of_blocks 4096)
    endif()
    dplasma_add_test(gelqf_hqr          gelqf_hqr 1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
    dplasma_add_test(gelqf_systolic     gelqf_systolic 1gpu_hip_shm -M 1300 -N 1940 -K 97 -t 320 ${OPTIONS} -g 1 -- --mca device_hip_memory_number_of_blocks 4096)
  endif (DPLASMA_HAVE_HIP)


  #   if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
  #     dplasma_add_test(heev "" ${PTG2DTD}_shm -N 4000 ${OPTIONS})
  #   else()
  #     dplasma_add_test(syev "" ${PTG2DTD}_shm -N 4000 ${OPTIONS})
  #   endif()
  #   dplasma_add_test(geqrf_p0 "" ${PTG2DTD}_shm -N 4000 -t 200 -i 32 -x --qr_a=2 --treel 0 --tsrr=0 -v=5)
  #   dplasma_add_test(geqrf_p1 "" ${PTG2DTD}_shm -N 4000 -t 200 -i 32 -x --qr_a=2 --treel 1 --tsrr=0 -v=5)
  #   dplasma_add_test(geqrf_p2 "" ${PTG2DTD}_shm -N 4000 -t 200 -i 32 -x --qr_a=2 --treel 2 --tsrr=0 -v=5)
  #   dplasma_add_test(geqrf_p3 "" ${PTG2DTD}_shm -N 4000 -t 200 -i 32 -x --qr_a=2 --treel 3 --tsrr=0 -v=5)
  #
endforeach()

#
# Distributed Memory Testings
#
if( MPI_C_FOUND )
  set(PROCS 4)
  set(CORES "")
  #set(CORES "-c;1")

  foreach(prec ${DPLASMA_PRECISIONS})

    # check the control and test matrices generation (zplrnt, zplghe, zplgsy, zpltmg) in distributed memory
    dplasma_add_test(print              ""    mpi:${PROCS} -N 64 -t 7 ${OPTIONS})

    # check the norms that are used in all other testings
    dplasma_add_test(lange              print mpi:${PROCS} -M 287 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(lanm2              print mpi:${PROCS} -M 287 -N 283 -K 97 -t 19 ${OPTIONS})

    # Need to add testings on zlacpy, zlaset, zgeadd, zlascal, zger, (zlaswp?)

    # BLAS Shared memory
    dplasma_add_test(trmm               lange mpi:${PROCS} -M 106 -N 150 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(trsm               trmm  mpi:${PROCS} -M 106 -N 150 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(gemm               lange mpi:${PROCS} -M 106 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(gemm_dtd           lange mpi:${PROCS} -M 106 -N 283 -K 97 -t 19 ${OPTIONS})
    # The dtd tests above leave P at its default of one process per row, so a 2d
    # grid has never been exercised through the insert_task interface. Same sizes
    # and grid as the 2gpu gemm_dtd test further down, but on the cpu chores, to
    # tell whether a failure there belongs to the device bodies or to the wrapper.
    dplasma_add_test(gemm_dtd           lange 2x2_mpi:${PROCS} -M 1940 -N 1300 -K 970 -t 320 -P 2 ${OPTIONS})
    dplasma_add_test(symm               lange mpi:${PROCS} -M 106 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(syrk               lange mpi:${PROCS} -M 287 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(syr2k              lange mpi:${PROCS} -M 287 -N 283 -K 97 -t 19 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(hemm             lange mpi:${PROCS} -M 106 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(herk             lange mpi:${PROCS} -M 287 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(her2k            lange mpi:${PROCS} -M 287 -N 283 -K 97 -t 19 ${OPTIONS})
    endif()

    # Cholesky
    dplasma_add_test(potrf              gemm mpi:${PROCS} -N 378 -t 19        ${OPTIONS})
    dplasma_add_test(potrf_dtd          gemm mpi:${PROCS} -N 378 -t 19        ${OPTIONS})
    dplasma_add_test(potrf_dtd_untied   gemm mpi:${PROCS} -N 378 -t 19        ${OPTIONS})
    dplasma_add_test(posv               gemm mpi:${PROCS} -N 457 -t 19 -K 367 ${OPTIONS})

    # QR / LQ
    dplasma_add_test(geqrf              gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(geqrf_rd           gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(geqrf_dtd          gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(gelqf              gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr            gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(unmlq            gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    else()
      dplasma_add_test(ormqr            gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(ormlq            gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    endif()

    # QR / LQ: HQR
    dplasma_add_test(geqrf_hqr          gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(gelqf_hqr          gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr_hqr        gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(unmlq_hqr        gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    else()
      dplasma_add_test(ormqr_hqr        gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(ormlq_hqr        gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    endif()

    # QR / LQ: systolic
    dplasma_add_test(geqrf_systolic     gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
    dplasma_add_test(gelqf_systolic     gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
      dplasma_add_test(unmqr_systolic   gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(unmlq_systolic   gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    else()
      dplasma_add_test(ormqr_systolic   gemm mpi:${PROCS} -M 487 -N 283 -K 97 -t 19 ${OPTIONS})
      dplasma_add_test(ormlq_systolic   gemm mpi:${PROCS} -M 287 -N 383 -K 97 -t 19 ${OPTIONS})
    endif()

    # LU
    dplasma_add_test(getrf_1d           gemm mpi:${PROCS} -N 378 -t 19 -P 1 ${OPTIONS})
    dplasma_add_test(getrf_incpiv       gemm mpi:${PROCS} -N 378 -t 19 -i 7 ${OPTIONS})
    dplasma_add_test(getrf_incpiv_dtd   gemm mpi:${PROCS} -N 378 -t 19 -i 7 ${OPTIONS})
    dplasma_add_test(getrf_ptgpanel     gemm mpi:${PROCS} -N 378 -t 19      ${OPTIONS})
    dplasma_add_test(getrf_nopiv        gemm mpi:${PROCS} -N 378 -t 19      ${OPTIONS})
    dplasma_add_test(getrf_qrf          gemm mpi:${PROCS} -N 378 -t 19 -i 7 ${OPTIONS})

    #dplasma_add_test(gesv "" mpi:${PROCS} -N 874 -K 367 -t 76       ${OPTIONS})
    dplasma_add_test(gesv_incpiv        gemm mpi:${PROCS} -N 874 -K 367 -t 17 -i 7 ${OPTIONS})

    # GPU Cholesky tests
    if (DPLASMA_HAVE_CUDA AND MPI_C_FOUND)
        dplasma_add_test(potrf potrf      1gpu_cuda_mpi:${PROCS} -N 3200 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096)
        dplasma_add_test(potrf potrf      1gpu_cuda_~knb_mpi:${PROCS} -N 1700 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096)
        dplasma_add_test(potrf potrf_1gpu 2gpu_cuda_mpi:${PROCS} -N 4600 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096)
        dplasma_add_test(gemm  gemm       2gpu_cuda_mpi:${PROCS} -N 1940 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096)
        dplasma_add_test(gemm  gemm       2gpu_cuda_lowmem_mpi:${PROCS} -N 1940 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_cuda_memory_number_of_blocks 21)
        # Long thin matrices under the same memory pressure: the paced GEMM once
        # gave them blocks of no tile row (wide) or no tile column (tall), and
        # died of a division by zero. Not named lowmem, so that CI runs them.
        dplasma_add_test(gemm  gemm       2gpu_cuda_wide_mpi:${PROCS} -M 960 -N 19200 -K 960 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_cuda_memory_number_of_blocks 21)
        dplasma_add_test(gemm  gemm       2gpu_cuda_tall_mpi:${PROCS} -M 19200 -N 960 -K 960 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_cuda_memory_number_of_blocks 21)
        # See the shm block for why M, N and K differ and are not tile multiples.
        dplasma_add_test(gemm_dtd gemm_dtd 2gpu_cuda_mpi:${PROCS} -M 1940 -N 1300 -K 970 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096)
        # See the shm block for what the hostsolve twin is for. Distributed, the
        # solve also pulls tiles the other process sent, so it is worth the pair
        # here too; without the baseline beside it a passing hostsolve run says
        # nothing about the device path.
        dplasma_add_test(trsm  trsm       1gpu_cuda_mpi:${PROCS} -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096)
        dplasma_add_test(trsm  trsm       1gpu_cuda_hostsolve_mpi:${PROCS} -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_cuda_memory_number_of_blocks 4096 --mca dplasma_trim_chores ztrsm:gpu)
    endif (DPLASMA_HAVE_CUDA AND MPI_C_FOUND)
    if (DPLASMA_HAVE_HIP AND MPI_C_FOUND)
        dplasma_add_test(potrf potrf      1gpu_hip_mpi:${PROCS} -N 3200 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_hip_memory_number_of_blocks 4096)
        dplasma_add_test(potrf potrf      1gpu_hip_~knb_mpi:${PROCS} -N 1700 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_hip_memory_number_of_blocks 4096)
        dplasma_add_test(potrf potrf_1gpu 2gpu_hip_mpi:${PROCS} -N 4600 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_hip_memory_number_of_blocks 4096)
        dplasma_add_test(gemm  gemm       2gpu_hip_mpi:${PROCS} -N 1940 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_hip_memory_number_of_blocks 4096)
        dplasma_add_test(gemm  gemm       2gpu_hip_lowmem_mpi:${PROCS} -N 1940 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_hip_memory_number_of_blocks 21)
        # Long thin matrices under the same memory pressure: the paced GEMM once
        # gave them blocks of no tile row (wide) or no tile column (tall), and
        # died of a division by zero. Not named lowmem, so that CI runs them.
        dplasma_add_test(gemm  gemm       2gpu_hip_wide_mpi:${PROCS} -M 960 -N 19200 -K 960 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_hip_memory_number_of_blocks 21)
        dplasma_add_test(gemm  gemm       2gpu_hip_tall_mpi:${PROCS} -M 19200 -N 960 -K 960 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_hip_memory_number_of_blocks 21)
        # See the shm block for why M, N and K differ and are not tile multiples.
        dplasma_add_test(gemm_dtd gemm_dtd 2gpu_hip_mpi:${PROCS} -M 1940 -N 1300 -K 970 -t 320 ${OPTIONS} -g 2 -P 2 -- --mca device_hip_memory_number_of_blocks 4096)
        # See the cuda block above.
        dplasma_add_test(trsm  trsm       1gpu_hip_mpi:${PROCS} -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_hip_memory_number_of_blocks 4096)
        dplasma_add_test(trsm  trsm       1gpu_hip_hostsolve_mpi:${PROCS} -M 1940 -N 300 -t 320 ${OPTIONS} -g 1 -P 2 -- --mca device_hip_memory_number_of_blocks 4096 --mca dplasma_trim_chores ztrsm:gpu)
    endif (DPLASMA_HAVE_HIP AND MPI_C_FOUND)

    # dplasma_add_test(potrf_pbq "" mpi:${PROCS} -N 4000 ${OPTIONS} -o PBQ)
    # dplasma_add_test(geqrf_pbq "" mpi:${PROCS} -N 4000 ${OPTIONS} -o PBQ)
    # dplasma_add_test(geqrf_p0 "" mpi:${PROCS} -N 4000 -t 200 -i 32 -x --qr_p=4 --qr_a=2 --treel 0 --tsrr=0 -v=5)
    # dplasma_add_test(geqrf_p1 "" mpi:${PROCS} -N 4000 -t 200 -i 32 -x --qr_p=4 --qr_a=2 --treel 1 --tsrr=0 -v=5)
    # dplasma_add_test(geqrf_p2 "" mpi:${PROCS} -N 4000 -t 200 -i 32 -x --qr_p=4 --qr_a=2 --treel 2 --tsrr=0 -v=5)
    # dplasma_add_test(geqrf_p3 "" mpi:${PROCS} -N 4000 -t 200 -i 32 -x --qr_p=4 --qr_a=2 --treel 3 --tsrr=0 -v=5)

    # if ( ${prec} STREQUAL "c" OR ${prec} STREQUAL "z" )
    #   dplasma_add_test(heev "" mpi:${PROCS} -N 2000 ${OPTIONS})
    # else()
    #   dplasma_add_test(syev "" mpi:${PROCS} -N 2000 ${OPTIONS})
    # endif()
  endforeach()

endif( MPI_C_FOUND )

