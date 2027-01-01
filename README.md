# gvec_fast

A C port of the 3D MHD equilibrium code [GVEC](https://gitlab.mpcdf.mpg.de/gvec-group/gvec) v1.5.1, written as a
drop-in replacement of the Fortran library under pygvec 1.5.1.

- **Same numbers.** On the supported cases the default build is bit-identical to the serial Fortran v1.5.1 build
  (gcc/gfortran 13.3, x86-64 with AVX2/FMA, netlib BLAS/LAPACK): state files, minimizer log, printed output, and
  every pygvec evaluation. On other compilers or CPUs the agreement is at rounding level.
- **Faster.** 3.4-4.5x faster than the serial Fortran build per solver run on one core, 4.7x for a pygvec script that
  runs and evaluates an equilibrium.
- **No change to pygvec scripts.** `gvec.run`, `gvec.load_state`, `state.evaluate`, `evaluate_sfl` (PEST and Boozer),
  `gvec.gframe` and the Picard current loop run unchanged; the backend is chosen with `GVEC_BACKEND=c`.
- **Optional speed-ups that are not bit-identical:** a folded zeta transform (`GVEC_FAST_ZETA=1`, 1.3-1.5x) and a
  CUDA path (`GVEC_GPU=1`, 1.9-2.4x per solver run on an RTX 3060).

`docs/HISTORY.md` describes how the port was done, the design decisions and the measurements.

## Requirements

Linux or WSL2 (Ubuntu 24.04 tested): `gcc`, `cmake` 3.22 or newer, `pkg-config`, `libnetcdf-dev`, `liblapack-dev`,
`libblas-dev`:

```bash
sudo apt install build-essential cmake pkg-config libnetcdf-dev liblapack-dev libblas-dev
```

For the Python backend: a Python environment with pygvec 1.5.1 (`pip install gvec==1.5.1`). For the comparison
tests against Fortran: `gfortran` and a build of GVEC v1.5.1 (see "Tests"). For the GPU path: the CUDA toolkit.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

This gives `build/gvec_c` (command line, same usage as the Fortran `gvec` executable) and `build/libgvec_c.so` (the
library used by the Python backend). The build uses `-march=native`; build on the machine that runs it.

CMake options:

| Option | Default | Effect |
|---|---|---|
| `GVEC_FAST_GEMM` | `OFF` | FMA in the Fourier-basis matrix products: 4-6 % faster, not bit-identical |
| `GVEC_CUDA` | `OFF` | compile the GPU path (`-DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc`; compute capability 8.6 unless `CMAKE_CUDA_ARCHITECTURES` is set) |

## Use

Command line:

```bash
build/gvec_c parameter.ini [restart_state.dat]
```

With pygvec, without installing anything:

```bash
GVEC_C_LIB=$PWD/build/libgvec_c.so PYTHONPATH=$PWD/python python -m gvec_cbackend my_script.py args...
```

or install a switch file into the Python environment once (`bash tools/install_cbackend.sh <python>`), after which
`GVEC_BACKEND=c python my_script.py` selects the C backend and the Fortran library stays the default. A stand-alone,
self-testing package with an installer can be assembled with `tools/make_package.sh <dir>` (see `package/README.md`).

Run-time switches (environment variables):

| Variable | Effect |
|---|---|
| `GVEC_BACKEND=c` | use the C backend in pygvec (with the switch file or `sitecustomize.py` of the package) |
| `GVEC_C_LIB` | path of `libgvec_c.so` |
| `GVEC_FAST_ZETA=1` | folded zeta transform: 1.3-1.5x faster solver, results differ at rounding level (states about 1e-16) |
| `GVEC_GPU=1` | GPU path (build with `GVEC_CUDA=ON`): results differ at rounding level; stops with an error if no GPU is usable |
| `GVEC_FBASE_CACHE_MB` | memory kept for shared Fourier bases of the Boozer transform (default 512) |

The C backend is single-threaded; for throughput, run independent cases in parallel with one thread each.

## Which settings are bit-identical

Compared with the serial Fortran GVEC v1.5.1 build on the reference cases (norm-relative differences; see
`docs/HISTORY.md` for the measurements):

| Setting | Bit-identical to Fortran v1.5.1 | Measured difference |
|---|---|---|
| default build, coordinate maps 1 and 21 | yes | 0 (states, minimizer log, printed output, all pygvec evaluations) |
| coordinate map 20 (Frenet) | no | states within 1e-12; printed log differs in the last digits |
| `GVEC_FBASE_CACHE_MB` (any value) | yes | 0 (changes memory use only) |
| `-DGVEC_CUDA=ON` build without `GVEC_GPU` | yes | 0 (the CPU code runs unchanged) |
| `-DGVEC_FAST_GEMM=ON` (package: `--fast-gemm`) | no | states about 4e-17, minimizer log about 3e-10 |
| `GVEC_FAST_ZETA=1` | no | states about 4e-16, minimizer log up to 6e-10, well depth about 1e-11 |
| `GVEC_GPU=1` | no | states about 2e-16, well depth 1e-11 to 3e-11 |
| another compiler, CPU or BLAS/LAPACK | not guaranteed | rounding level (about 1e-11 in a state after 1000 iterations) |

With every setting the iteration counts and the set of output files are the same as with the Fortran code. In the
settings that are not bit-identical, the columns `min_dW`, `max_dW` and `sum_dW` of the minimizer log can differ by
much more in relative terms (up to 6e-4): they are differences of two nearly equal energies, and the absolute
difference is one last-digit step of the energy (about 3e-17). `GVEC_GPU` is ignored for bases that use
`GVEC_FAST_ZETA`; the GPU's Fourier transforms on their own are bit-identical to the CPU, its pointwise kernels and
sums are not. The Fortran OpenMP build itself differs from the serial build by 3e-15 to 4e-14 in the states.

## Supported features

Coordinate maps `which_hmap` 1 (torus with R and Z as coordinates; bit-identical), 21 (axis and frame from a netCDF file; bit-identical) and 20 (Frenet frame; states
within 1e-12), polynomial and B-spline profiles, the B-spline radial basis, restarts, fixed iota and zero net current
(through pygvec), the accelerated and the plain gradient-descent minimizer, all `_state` evaluation routines of
pygvec, the PEST and Boozer transforms.

Not supported (these stop with `NotImplementedError`): coordinate maps 3 and 10, VMEC initialisation, the Fortran
visualisation outputs (`hmap_nvisu>0`, `visu1D/2D/3D>0`, `SFLout>-1`), `testlevel>0`, MPI, `gvec.coils`,
`_state.minimize`. pygvec versions other than 1.5.1 are untested.

## Tests

```bash
GVEC_BUILD=$PWD/build bash tests/run_all.sh
```

builds the tree and runs 14 test groups against the reference outputs in `testcases/` (example cases of GVEC v1.5.1
with output of the serial Fortran build, see `testcases/README.md`). Settings are in `tests/env.sh`:

| Variable | Meaning |
|---|---|
| `GVEC_BUILD` | CMake build directory (default `~/gvec_c_build`) |
| `GVEC_PY` | Python with pygvec 1.5.1 on its Fortran backend (default `~/gvec_env/bin/python`, else `python3`) |
| `GVEC_F_BUILD` | serial Fortran GVEC v1.5.1 build (`lib/libGVEC.a`, `include/`) for the unit-level comparisons |
| `GVEC_REF` | reference cases (default `testcases/`) |

The groups that compare internal arrays with the Fortran code (parameter edge cases, radial basis, Fourier basis,
profiles, maps) need `gfortran` and the Fortran build; without them they are reported as `SKIP`. To get the Fortran
build: clone GVEC, then `GVEC_SRC_GIT=<clone> GVEC_UPSTREAM=<worktree> bash tools/build_v151.sh` (see `UPSTREAM.md`).
The end-to-end, pygvec and Boozer groups need only pygvec.

## Layout

| Path | Content |
|---|---|
| `src/` | the C port (solver, bases, maps, state evaluation, Boozer transform, library interface, CUDA path) |
| `python/gvec_cbackend/` | the replacement of `gvec.lib` for pygvec |
| `tests/` | test groups (`run_all.sh`) and the Fortran/C driver programs of the unit-level comparisons |
| `testcases/` | reference cases with Fortran v1.5.1 output |
| `tools/` | comparison, dump, profiling and packaging tools |
| `package/` | installer, self-test and README of the stand-alone package |
| `docs/` | `HISTORY.md` (decisions and results), `design/` (working notes per Fortran module) |

## License

MIT (`LICENSE`). This is a derivative of GVEC, Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma
Physics, also MIT licensed (`LICENSE-GVEC.txt`). The test cases in `testcases/` are GVEC examples. The Fortran source
is not included; `UPSTREAM.md` names the exact version the port follows.
