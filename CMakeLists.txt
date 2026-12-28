cmake_minimum_required(VERSION 3.22)
project(gvec_c C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# Same floating-point setting as the Fortran reference build (gfortran -O3 -march=native, FMA contraction allowed,
# no -ffast-math). Measured on the radial basis: 270 of 304 dumps bit-identical to Fortran with these flags,
# 180 with -O2 -ffp-contract=off (tests/run_sbase_test.sh). gnu11 because -std=c11 disables FMA contraction.
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_EXTENSIONS ON)
# -fopenmp-simd + GVEC_LIBMVEC: vectorised sin/cos/exp/pow from glibc libmvec, as gfortran uses them via
# math-vector-fortran.h (Fourier basis: 221 of 228 dumps bit-identical with this, tests/run_fbase_test.sh).
set(CMAKE_C_FLAGS_RELEASE "-O3 -march=native -ffp-contract=fast -fopenmp-simd -DGVEC_LIBMVEC")
# C only: nvcc does not take these (the C flags are the same as before the CUDA option existed)
add_compile_options($<$<COMPILE_LANGUAGE:C>:-Wall> $<$<COMPILE_LANGUAGE:C>:-Wextra>)

# GVEC_CUDA (default OFF): GPU path for the Fourier transforms and the pointwise grid work (src/gvec_gpu.cu), selected
# at run time with GVEC_GPU=1. The Fourier transforms are bit-identical to the CPU path; the device-resident grid
# arrays differ at rounding level (docs/HISTORY.md, section "GPU path"). Needs the CUDA toolkit (nvcc, cudart);
# configure with -DGVEC_CUDA=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc.
option(GVEC_CUDA "GPU (CUDA) path, selected at run time with GVEC_GPU=1" OFF)
if(GVEC_CUDA)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 86)   # Ampere consumer GPUs (compute capability 8.6); override with -DCMAKE_CUDA_ARCHITECTURES
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
endif()
message(STATUS "GVEC_CUDA = ${GVEC_CUDA}")

find_package(OpenMP)
find_package(PkgConfig REQUIRED)
pkg_check_modules(NETCDF REQUIRED IMPORTED_TARGET netcdf)

add_library(gvec_core
  src/ffmt.c
  src/gvec_util.c
  src/readin.c
  src/statefile.c
  src/csvlog.c
  src/ncfile.c
  src/linalg.c
  src/gemm.c
  src/bspline.c
  src/sbase.c
  src/fbase.c
  src/profiles.c
  src/hmap.c
  src/sol_var.c
  src/bff.c
  src/lambda_solve.c
  src/dump.c
  src/mhd3d.c
  src/mhd3d_evalfunc.c
  src/gvec_run.c
  src/gvec_state.c
  src/sfl_boozer.c
)
target_include_directories(gvec_core PUBLIC src)
# PIC so that the core can go into libgvec_c.so. -fno-semantic-interposition keeps the inlining (and therefore the
# FMA contraction) of the non-PIC build: with plain -fPIC GCC may not inline global functions defined in the same file.
set_target_properties(gvec_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(gvec_core PRIVATE $<$<COMPILE_LANGUAGE:C>:-fno-semantic-interposition>)
if(GVEC_CUDA)
  target_sources(gvec_core PRIVATE src/gvec_gpu.cu)
  # --fmad=false: no FMA contraction in device code (the fixed-order kernels also use __dmul_rn/__dadd_rn explicitly)
  set_source_files_properties(src/gvec_gpu.cu PROPERTIES COMPILE_OPTIONS "--fmad=false")
  target_compile_definitions(gvec_core PUBLIC GVEC_CUDA=1)
  target_link_libraries(gvec_core PUBLIC CUDA::cudart)
endif()
# GVEC_FAST_GEMM (default OFF): when ON, gemm.c uses FMA (multiply and add fused, one rounding). About 1.5-2x faster kernels, but the
# results differ from the Fortran build in the last bit (rounding level, grows to ~1e-11 in states over 1000 iterations).
# OFF (default): gemm.c has no FMA and reproduces the netlib DGEMM bit for bit; the bit-identity tests (tests/run_all.sh) need OFF.
# Measured gain of ON: 2-8 % of the total run time (docs/HISTORY.md).
option(GVEC_FAST_GEMM "FMA in the Fourier-basis matrix products (not bit-identical to Fortran)" OFF)
if(GVEC_FAST_GEMM)
  set_source_files_properties(src/gemm.c PROPERTIES COMPILE_OPTIONS "-ffp-contract=fast")
  target_compile_definitions(gvec_core PUBLIC GVEC_FAST_GEMM=1)
else()
  set_source_files_properties(src/gemm.c PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
endif()
message(STATUS "GVEC_FAST_GEMM = ${GVEC_FAST_GEMM}")
# the same netlib reference LAPACK/BLAS as the Fortran build (results depend on the library)
find_library(LAPACK_LIB NAMES lapack PATHS /usr/lib/x86_64-linux-gnu NO_DEFAULT_PATH)
find_library(BLAS_LIB NAMES blas PATHS /usr/lib/x86_64-linux-gnu NO_DEFAULT_PATH)
target_link_libraries(gvec_core PUBLIC m PkgConfig::NETCDF ${LAPACK_LIB} ${BLAS_LIB} mvec)
if(OpenMP_C_FOUND)
  target_link_libraries(gvec_core PUBLIC OpenMP::OpenMP_C)
endif()

add_executable(gvec_c src/main.c)
target_link_libraries(gvec_c PRIVATE gvec_core)

# shared library with the pygvec entry points (src/gvec_lib.h), used by python/gvec_cbackend
add_library(gvec_c_shared SHARED src/gvec_lib.c)
target_compile_options(gvec_c_shared PRIVATE $<$<COMPILE_LANGUAGE:C>:-fno-semantic-interposition>)
target_link_libraries(gvec_c_shared PRIVATE gvec_core)
set_target_properties(gvec_c_shared PROPERTIES OUTPUT_NAME gvec_c)

# unit tests that need no Fortran reference (the comparison tests are driven by tests/run_all.sh)
add_executable(test_state tests/test_state.c)
target_link_libraries(test_state PRIVATE gvec_core)
add_executable(test_csv tests/test_csv.c)
target_link_libraries(test_csv PRIVATE gvec_core)
add_executable(test_gemm tests/test_gemm.c)
target_link_libraries(test_gemm PRIVATE gvec_core)
add_executable(test_nc tests/test_nc.c)
target_link_libraries(test_nc PRIVATE gvec_core)
