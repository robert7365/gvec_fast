cmake_minimum_required(VERSION 3.22)
project(gvec_fast C)

# Standalone build of the GVEC C port (library libgvec_c.so for the Python backend, and the command line program gvec_c).
# Normally built by install.sh. Needs: gcc, cmake, pkg-config, libnetcdf-dev, liblapack-dev, libblas-dev.

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS ON)   # gnu11: -std=c11 would disable FMA contraction and change the last bits
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# Same floating-point settings as the Fortran reference build of GVEC (gfortran -O3 -march=native, FMA contraction
# allowed, no -ffast-math), so that results are bit-identical to the Fortran code on the same compiler and CPU.
# -march=native: build on the machine that runs the code.
set(CMAKE_C_FLAGS_RELEASE "-O3 -march=native -ffp-contract=fast -fopenmp-simd -DGVEC_LIBMVEC")
add_compile_options(-Wall -Wextra -Wno-unused-parameter)

# GVEC_FAST_GEMM=OFF (default): the Fourier-basis matrix products reproduce the netlib DGEMM bit for bit.
# ON: they use FMA, 4-6 % faster overall, results differ from the Fortran code in the last bits (rounding level).
option(GVEC_FAST_GEMM "FMA in the Fourier-basis matrix products (not bit-identical to the Fortran code)" OFF)

find_package(PkgConfig REQUIRED)
pkg_check_modules(NETCDF REQUIRED IMPORTED_TARGET netcdf)

add_library(gvec_core
  src/ffmt.c src/gvec_util.c src/readin.c src/statefile.c src/csvlog.c src/ncfile.c src/linalg.c src/gemm.c
  src/bspline.c src/sbase.c src/fbase.c src/profiles.c src/hmap.c src/sol_var.c src/bff.c src/lambda_solve.c
  src/dump.c src/mhd3d.c src/mhd3d_evalfunc.c src/gvec_run.c src/gvec_state.c src/sfl_boozer.c
)
target_include_directories(gvec_core PUBLIC src)
set_target_properties(gvec_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(gvec_core PRIVATE -fno-semantic-interposition)
if(GVEC_FAST_GEMM)
  set_source_files_properties(src/gemm.c PROPERTIES COMPILE_OPTIONS "-ffp-contract=fast")
  target_compile_definitions(gvec_core PUBLIC GVEC_FAST_GEMM=1)
else()
  set_source_files_properties(src/gemm.c PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
endif()
message(STATUS "GVEC_FAST_GEMM = ${GVEC_FAST_GEMM}")

# The reference (netlib) LAPACK/BLAS, as in the Fortran build: results depend on the library.
find_library(LAPACK_LIB NAMES lapack PATHS /usr/lib/x86_64-linux-gnu NO_DEFAULT_PATH)
find_library(BLAS_LIB NAMES blas PATHS /usr/lib/x86_64-linux-gnu NO_DEFAULT_PATH)
if(NOT LAPACK_LIB)
  find_library(LAPACK_LIB NAMES lapack REQUIRED)
endif()
if(NOT BLAS_LIB)
  find_library(BLAS_LIB NAMES blas REQUIRED)
endif()
get_filename_component(BLAS_REAL "${BLAS_LIB}" REALPATH)
get_filename_component(LAPACK_REAL "${LAPACK_LIB}" REALPATH)
message(STATUS "BLAS:   ${BLAS_REAL}")
message(STATUS "LAPACK: ${LAPACK_REAL}")
if(BLAS_REAL MATCHES "openblas|mkl|atlas|blis" OR LAPACK_REAL MATCHES "openblas|mkl|atlas|blis")
  message(WARNING "BLAS/LAPACK is not the netlib reference library. The code runs, but results differ from the Fortran "
                  "code in the last bits. For bit-identical results select the reference library: "
                  "sudo update-alternatives --config libblas.so.3-x86_64-linux-gnu (and liblapack.so.3-...).")
endif()
target_link_libraries(gvec_core PUBLIC m PkgConfig::NETCDF ${LAPACK_LIB} ${BLAS_LIB} mvec)

add_executable(gvec_c src/main.c)
target_link_libraries(gvec_c PRIVATE gvec_core)

add_library(gvec_c_shared SHARED src/gvec_lib.c)
target_compile_options(gvec_c_shared PRIVATE -fno-semantic-interposition)
target_link_libraries(gvec_c_shared PRIVATE gvec_core)
set_target_properties(gvec_c_shared PROPERTIES OUTPUT_NAME gvec_c)
