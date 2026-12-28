# History of the port: design decisions and results

This is the condensed development log of the C port of GVEC v1.5.1. The working notes per module are in
`docs/design/`. All times are wall-clock times on one CPU thread unless stated otherwise.

## Goal and acceptance rule

Replace the Fortran library under pygvec 1.5.1 by a C library with the same results, then make it fast. "Same" is
measured against the serial Fortran build of the GVEC v1.5.1 tag, compiled with gfortran 13.3
(`-O3 -march=native`, netlib BLAS/LAPACK):

| Output | Rule |
|---|---|
| state files (`*_State_*.dat`) | norm-relative difference at most 1e-12 per array; the default (exact) build is bit-identical |
| minimizer log (`logMinimizer_*.csv`) | at most 1e-9 per column |
| run | same iteration count, same set of output files |

The rule comes from the Fortran code itself: repeated serial Fortran runs are bit-identical, and the Fortran build
with 8 OpenMP threads differs from the serial build by 3e-15 to 4e-14 in the final states and by up to 5e-11 in the
CSV norms.

Scope: what pygvec 1.5.1 reaches through `gvec.lib`: the run entry point (`start_rungvec`), the state evaluation of
`src/pygvec/state.F90`, and the Boozer and PEST transforms. pygvec's Python layer (run driver, stages, restarts, the
Picard current loop, `quantities.py`) runs unchanged on top of the C library. Coordinate maps: 21 (axis and frame from
a netCDF file) and 20 (Frenet frame).

## Strategy

1. **Port from the inside out and compare every piece with Fortran.** A patched copy of the Fortran source writes
   intermediate arrays to binary dump files (`tools/patch_dbg.py`, `docs/dump_layer.md`); the C code writes the same
   dumps and `tools/gvecdump.py` compares them. Small Fortran driver programs linked against `libGVEC.a` test the
   bases, profiles and maps in isolation (`tests/*_f.f90`).
2. **Translate first, optimise second.** The first C version follows the Fortran data layout (column-major, the same
   index bounds through accessor macros) and loop order.
3. **No fast-math, no hidden algorithm changes.** Every change of a summation order is a separate, measured decision.

## Phases

| Phase | Content | Result |
|---|---|---|
| 0 | reference cases, Fortran builds, dump layer, design notes per module | rounding baseline of the Fortran code (above) |
| 1 | number formatting, parameter parser, state files, CSV log, netCDF reader | byte-identical output; 220 374 formatted fields, 0 mismatches |
| 2 | radial B-spline basis, Fourier and tensor basis, profiles | 304, 236 and 149 of 149 test dumps bit-identical |
| 3 | maps 21 and 20, MHD energy, force, preconditioner, minimizer, restart | map 21 bit-identical end to end (up to 1104 iterations); map 20 within 1e-12 |
| 4 | state evaluation, PEST angles, Boozer transform, Python backend | 257 evaluated arrays per state bit-identical; Boozer arrays and 4000 Newton start points bit-identical |
| 5 | single-core performance | 3.4-4.5x faster than Fortran, still bit-identical |
| 6 | GPU (CUDA) | 1.9-2.4x per solver run on an RTX 3060, rounding-level differences |

### How gfortran rounds

Bit-identity with the Fortran build needed the floating-point contraction of gfortran to be reproduced, routine by
routine, from the disassembly of `libGVEC.a`:

- gfortran fuses multiply-adds in straight-line code (`-ffp-contract=fast` is its default); which product of
  `a*b + c*d` is fused depends on the front end. The C build uses the same flags and writes the ambiguous cases out
  with `fma()` and an empty `asm` barrier (`GVEC_NOFUSE`).
- `DOT_PRODUCT` and `SUM(a*b)` are vectorised in order (products rounded, added in blocks, an odd last element
  fused): `gvec_fdot` in `src/vecmath.h`. Three-element sums use two different patterns depending on the routine.
- gfortran calls the libmvec SIMD `sin`/`cos`/`exp`/`pow` in vectorised loops and scalar libm in remainders; the C
  build calls the same variants (`-fopenmp-simd -DGVEC_LIBMVEC`, `-lmvec`), with the same loop shapes.
- Calls through Fortran type-bound procedures are never inlined, so some C functions are marked `noipa` to keep GCC
  from specialising them.
- One wrong pattern (every product rounded in `sol_var%norm_2`) caused a 1-ulp difference in one force norm at
  iteration 8, which reached 3.9e-11 in the final state after 1104 iterations. Hence the strict rule.

Bit-identity holds for the compiler and CPU family used (gcc 13.3, x86-64 with AVX2/FMA) and netlib BLAS/LAPACK.
Elsewhere the agreement is at rounding level, which is still within the acceptance rule.

### Python backend

pygvec reaches the Fortran code only through the module `gvec.lib`. The C backend (`python/gvec_cbackend/`, ctypes)
serves that module with the same f90wrap signatures, selected by `GVEC_BACKEND=c` (a `.pth` start-up hook or
`sitecustomize.py`, so multiprocessing workers use it too) or by `python -m gvec_cbackend script.py`. A GVEC abort
returns an error code with the Fortran message layout, and the backend raises the same exception types and messages
as f90wrap. A backend that was requested but cannot be loaded stops the process; it never falls back silently.

Verification through full pygvec runs: a driver script with stages and fixed iota (2152 iterations), and the same
with zero net current (Picard current loop, 5 stages, 26 GVEC runs): summary and all state files bit-identical. The
only differing columns are `min_dW`, `max_dW`, `sum_dW` of the CSV log, because the pip build of pygvec uses OpenMP
and sums the energy in a different order than the serial build (the pip library against the serial Fortran build
shows the same three columns).

## Performance work (CPU)

| Step | What | Effect |
|---|---|---|
| matrix products | 82 % of the time was in netlib `dgemm_` on small matrices (26x17x8, 13x353x34). `src/gemm.c` keeps netlib's summation order per element, compiled without FMA, with an 8x4 register tile and padded remainder rows | kernels 5-10x faster, bit-identical; whole run 3.4x (low resolution) to 4.5x (high resolution) faster than Fortran |
| frame cache | pygvec's point-wise map evaluations recomputed the axis frame for every point; the frame depends only on zeta | cached by zeta; a test `gvec.run` with evaluation 62 s to 8 s, bit-identical |
| Boozer transform | shared read-only Fourier bases (`gvec_fbase_init_cached`, `GVEC_FBASE_CACHE_MB`), lambda projections in blocks of 2 modes | 20 % faster, peak memory 5.5 GB to 1.4 GB on a low-resolution case, bit-identical (block size 8 was 1.8x slower at high resolution) |
| state evaluation | map auxiliary data computed once per distinct zeta; 1D sin/cos tables built once per call | a zero-current driver run 142.7 s to 118.7 s (17 %), bit-identical |

Measured on a laptop (Intel Core Ultra 7 155U), idle, one thread:

| Case | Fortran serial | C (exact) | Speed-up |
|---|---|---|---|
| low resolution, M3 N8, 2 elements, 1104 iterations | 34.95 s | 10.16 s | 3.4x |
| high resolution, M6 N16, 5 elements, 12 iterations | 5.52 s | 1.36 s | 4.1x |
| high resolution, 300 iterations | 94.18 s | 20.84 s | 4.5x |
| pygvec driver script, fixed iota (run plus evaluation) | 150 s | 32 s | 4.7x |

With many independent runs at once the gain shrinks (1.9x with 12 parallel runs on that hybrid CPU), because every
run slows down when all cores are busy.

### Options that are not bit-identical (off by default)

- `GVEC_FAST_GEMM=ON` (CMake): FMA in the matrix products. 4-6 % faster. States agree to 4e-17.
- `GVEC_FAST_ZETA=1` (environment variable): folded zeta transform. The cos and sin rows of the zeta basis are even and
  odd in n, so the +n and -n coefficients are combined first; the zeta grid is symmetric under
  zeta -> 2pi/nfp - zeta, so the product runs over half the points. The zeta stage needs 4x fewer flops. Solver
  1.3-1.5x faster, Boozer 1.3-1.6x. States agree to 4e-16, the well depth of a driver run to 1e-11, same iteration
  counts.

Rejected: a real FFT in zeta (the grids have prime or awkward lengths, for example 353 points with 17 frequencies, so
a Bluestein transform would cost more than the direct product; FFTW is GPL); OpenMP inside one run (the target
workload is many independent runs).

### What a solver run spends its time on

After the matrix-product work (low-resolution case): Fourier products about 50 %, preconditioner build 15-18 %, force
11 %, map 8 %, auxiliary grid quantities 6 %. The product kernel runs at about 27 GFlop/s, close to the AVX2 limit
without FMA, so further bit-identical gains on the CPU are small.

## GPU path

Intel integrated GPU (OpenCL, FP64): 47-52 GFlop/s peak, about two CPU cores of `gemm.c`. Not used.

NVIDIA RTX 3060 (CUDA 13.5), measured before the port: FP64 peak 183 GFlop/s with FMA, 91.5 GFlop/s with separate
multiply and add (needed for bit-identity). A fixed-order kernel (one thread per output element, sum in order,
`__dmul_rn`/`__dadd_rn`) reached 93-97 % of that and was bit-identical to the CPU products; cuBLAS was 1.2-1.8x faster
but not bit-identical.

- **Step 1** (bit-identical): the Fourier transforms of all Gauss points on the GPU. Little gain, because the grid
  arrays (12-60 MB per iteration) still crossed PCIe.
- **Step 2** (rounding-level differences, accepted on purpose): the map, the auxiliary quantities, the energy sum, the
  force coefficients and the preconditioner grid sums also run on the GPU; only coefficients and small results cross
  PCIe. The transforms stay bit-identical; the pointwise kernels are fused differently by the CUDA compiler and the
  sums are tree reductions. States agree with Fortran to 2e-16, iteration counts are equal; the well depth of a driver
  run differs by 1e-11 to 3e-11.

| Case (desktop PC, Intel Core i7-12700, RTX 3060) | CPU | GPU | Gain |
|---|---|---|---|
| low-resolution solver run | 10.4-10.7 s | 5.7 s | 1.9x |
| high-resolution solver run, 300 iterations | 20.6-21.2 s | 8.7-8.8 s | 2.4x |
| pygvec driver script, fixed iota | 30.3 s | 20.9 s | 1.45x |
| pygvec driver script, zero net current | 131.7 s | 115.9 s | 1.14x |

The zero-current driver gains least: a profile showed 33 s of 159 s in the 32 solver runs and most of the rest in
pygvec's quantity evaluation for the Picard current loop (state evaluation calls into the C library, and pygvec's own
xarray/numpy work). The GPU path is off unless `GVEC_GPU=1` is set in a build with `-DGVEC_CUDA=ON`; it is not used
together with `GVEC_FAST_ZETA`.

## Not ported

`gvec.coils` (Biot-Savart), `_state.minimize`, MPI, the Fortran visualisation outputs (`hmap_nvisu>0`,
`visu1D/2D/3D>0`, `SFLout>-1`), `testlevel>0`, VMEC initialisation, the coordinate maps other than 21 and 20, the
discontinuous radial basis, the stand-alone SFL tool (`t_transform_sfl`). These raise `NotImplementedError` with the
name of the parameter.
