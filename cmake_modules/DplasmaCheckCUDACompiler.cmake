#
# Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
#
# dplasma_check_cuda_compiler(<result> [FLAGS <flag>...])
#
# Sets <result> to whether CUDA can be enabled with the compiler, host
# compiler, flags and architectures this build uses, plus FLAGS. A failed
# enable_language(CUDA) is fatal and cannot be retried in the same project, so
# the check enables CUDA in a separate project. The outcome is cached until
# one of these inputs changes.
function(dplasma_check_cuda_compiler result)
  cmake_parse_arguments(PARSE_ARGV 1 arg "" "" "FLAGS")
  string(STRIP "${CMAKE_CUDA_FLAGS} ${arg_FLAGS}" flags)

  # A failed check_language(CUDA), such as PaRSEC's, leaves CMAKE_CUDA_COMPILER
  # set to NOTFOUND; enable_language(CUDA) then searches again, and so does the
  # separate project.
  set(init_cache "set(CMAKE_CUDA_FLAGS [==[${flags}]==] CACHE STRING \"\")\n")
  foreach(var CMAKE_CUDA_COMPILER CMAKE_CUDA_HOST_COMPILER CMAKE_CUDA_ARCHITECTURES
              CMAKE_MAKE_PROGRAM CMAKE_TOOLCHAIN_FILE)
    if(DEFINED ${var} AND NOT "${${var}}" MATCHES "NOTFOUND$")
      string(APPEND init_cache "set(${var} [==[${${var}}]==] CACHE STRING \"\")\n")
    endif()
  endforeach()

  string(SHA1 signature "${init_cache}$ENV{CUDACXX}$ENV{CUDAHOSTCXX}$ENV{CUDAFLAGS}")
  if(DEFINED ${result} AND "${signature}" STREQUAL "${${result}_SIGNATURE}")
    return()
  endif()

  set(probe_dir "${CMAKE_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/${result}")
  file(REMOVE_RECURSE "${probe_dir}")
  file(WRITE "${probe_dir}/init.cmake" "${init_cache}")
  file(WRITE "${probe_dir}/CMakeLists.txt"
    "cmake_minimum_required(VERSION ${CMAKE_VERSION})\n"
    "project(${result} LANGUAGES CUDA)\n")

  set(generator_args -G "${CMAKE_GENERATOR}")
  if(CMAKE_GENERATOR_PLATFORM)
    list(APPEND generator_args -A "${CMAKE_GENERATOR_PLATFORM}")
  endif()
  if(CMAKE_GENERATOR_TOOLSET)
    list(APPEND generator_args -T "${CMAKE_GENERATOR_TOOLSET}")
  endif()

  message(CHECK_START "Checking whether nvcc can compile with flags '${flags}'")
  execute_process(COMMAND ${CMAKE_COMMAND} ${generator_args} -C init.cmake -S . -B build
                  WORKING_DIRECTORY "${probe_dir}"
                  OUTPUT_VARIABLE output ERROR_VARIABLE output
                  RESULT_VARIABLE rc)
  file(WRITE "${probe_dir}/output.log" "${output}")
  if(rc EQUAL 0)
    message(CHECK_PASS "yes")
    set(works ON)
  else()
    message(CHECK_FAIL "no (see ${probe_dir}/output.log)")
    set(works OFF)
  endif()
  set(${result} ${works} CACHE INTERNAL "Whether nvcc can compile with flags '${flags}'")
  set(${result}_SIGNATURE "${signature}" CACHE INTERNAL "Inputs of the ${result} check")
  set(${result}_LOG "${probe_dir}/output.log" CACHE INTERNAL "Output of the ${result} check")
endfunction()
