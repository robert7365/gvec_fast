# gvec_fast: a faster GVEC for pygvec (C backend)

A drop-in replacement of the Fortran library under pygvec 1.5.1. Scripts do not change: `gvec.run(...)`,
`gvec.load_state(...)`, `state.evaluate(...)`, `gvec.gframe`, the Picard current loop, the Boozer and PEST
transforms all work as before, on a C implementation of GVEC v1.5.1 that gives the **same numbers** (bit-identical
on every supported case tested, see "What was verified"). It runs on Linux or WSL, next to an existing pygvec
environment, and is switched on and off per run with an environment variable.

## How much faster

Measured on a laptop (Intel Core Ultra 7 155U, WSL2 Ubuntu 24.04, gcc 13.3), one thread, against the Fortran library
that `pip install gvec` provides:

| job | Fortran | C backend | gain |
|---|---|---|---|
| GVEC solver alone, low resolution (M3 N8, 2 elements, 1104 iterations) | 34.9 s | 10.2 s | 3.4x |
| GVEC solver alone, high resolution (M6 N16, 5 elements, 300 iterations) | 94 s | 21 s | 4.5x |
| a pygvec script: `gvec.run` plus well-depth evaluation, fixed iota | 150 s | 32 s | 4.7x |

The C backend is single-threaded. With many independent runs at once the gain shrinks (about 2x with all cores of a
hybrid laptop CPU busy), because every run slows down when the machine is fully loaded.

## Requirements

Linux or WSL (Ubuntu 24.04 tested) with `gcc`, `cmake`, `pkg-config`, `libnetcdf-dev`, `liblapack-dev`,
`libblas-dev` (`sudo apt install build-essential cmake pkg-config libnetcdf-dev liblapack-dev libblas-dev`), and a
Python environment with pygvec 1.5.1 (`pip install gvec==1.5.1`). No Fortran compiler is needed. The package is built
for the machine it is installed on (`-march=native`): copy it as source, not with the built `lib/` and `bin/`.

## Install (about 2 minutes)

```bash
cd gvec_fast
bash install.sh --venv <python environment>     # further options: --no-hook, --fast-gemm, --jobs N
```

`--venv` defaults to `~/gvec_env`. `install.sh` checks the requirements, builds `lib/libgvec_c.so` and `bin/gvec_c`,
writes one small file (`gvec_cbackend_<id>.pth`) into the Python environment and runs the self-test, which must end
with `self-test: all checks pass`. Nothing else in the environment is touched; pygvec itself is not modified.

## Use it

The switch is the environment variable `GVEC_BACKEND=c`. Without it everything runs on Fortran as before.

```bash
GVEC_BACKEND=c python my_script.py ...        # with the .pth switch installed
bash run_fast.sh my_script.py ...             # same, without the install step (--no-hook)
```

A script can also choose for itself, before the first `import gvec` and before starting worker processes
(`select_demo.py` is a tested example):

```python
import os
os.environ["GVEC_BACKEND"] = "c"          # inherited by multiprocessing workers
import gvec_cbackend
gvec_cbackend.activate()
```

`python check_backend.py` prints which backend a process gets. In a script, `getattr(gvec.lib, "BACKEND", "fortran")`
returns `"c"` on the C backend. A run that asked for the C backend and cannot get it stops with a message; it never
falls back silently. `multiprocessing` workers (spawn and fork) use the C backend too. `OMP_NUM_THREADS` has no
effect on the C backend: for throughput, run independent cases in parallel with one thread each.

## What was verified

Against the Fortran pygvec 1.5.1 on the same machine, one thread each:
- command line runs of the reference cases (low and high resolution, 0 to 1104 iterations, coordinate map 21):
  state files, minimizer log and printed output identical;
- 257 evaluated arrays per reference state (all pygvec evaluation routines, well depth, Mercier terms, I_tor, B, J,
  PEST field-line evaluation): bit-identical;
- a pygvec driver script with fixed iota and with zero net current (Picard loop, 26 GVEC runs): summary and all state
  files identical;
- Boozer transform (`get_boozer`, `get_boozer_angles`, `evaluate_sfl(..., sfl="boozer")`): all arrays bit-identical;
  4000 random starting points of the angle search bit-identical; error messages and exception types identical.

Bit-identity holds for gcc 13.3 on x86-64 with AVX2/FMA and the netlib BLAS/LAPACK of Ubuntu. On other machines
expect agreement at rounding level (about 1e-16 per operation, 1e-11 in a state after 1000 iterations). `install.sh`
warns if OpenBLAS or MKL replaces the netlib libraries. The coordinate map 20 (Frenet frame) agrees at rounding level
(states within 1e-12). The self-test (`bash selftest/selftest.sh`) can be run at any time; it needs no Fortran GVEC.

## Not supported (these raise a clear error)

- `gvec.coils` (Biot-Savart) and `_state.minimize`;
- MPI;
- the Fortran visualisation outputs (`hmap_nvisu>0`, `visu1D/2D/3D>0`, `SFLout>-1`), `testlevel>0`, VMEC initial
  equilibrium, and coordinate maps other than `which_hmap` 1 (torus with R and Z as coordinates), 21 (axis and frame from a netCDF file) and 20 (Frenet);
- pygvec versions other than 1.5.1 are untested.

Small differences: the text printed to GVEC's stdout file by `get_boozer` differs from the Fortran; calling
`_state.init_boozer` before a state exists raises an error where the Fortran library crashes.

## Option `--fast-gemm`

`bash install.sh --fast-gemm` uses fused multiply-add in the Fourier-basis matrix products. About 4 to 6 % faster,
but the results differ from the Fortran in the last bits.

## Troubleshooting

- `$'\r': command not found` or `bad interpreter`: line endings were changed (for example by Windows). Run
  `sed -i 's/\r$//' *.sh selftest/*.sh` in the package directory.
- `libgvec_c.so not found`: run `install.sh` again, or set `GVEC_C_LIB=/path/to/libgvec_c.so`.
- `GVEC_BACKEND=c was requested but ... could not be activated`: the message says why (library missing, or gvec was
  imported before the backend was activated).
- Results differ from Fortran in the last digits: check `readlink -f /usr/lib/x86_64-linux-gnu/libblas.so.3`; it
  should be the netlib `.../blas/libblas.so.3.12.0`.
- The first self-test check fails: the build is broken; see `build.log` in `~/.cache/gvec_fast_build/<id>/` (the id
  is the one in the name of the switch file; each package has its own build directory).

## Remove or update

- Switch off: unset `GVEC_BACKEND`. Remove the switch file: `bash install.sh --uninstall`. Delete the folder to
  remove everything else.
- Rebuild after changing the source: `bash install.sh`.

## Contents

`src/` C sources, `python/gvec_cbackend/` the pygvec replacement of `gvec.lib`, `python/sitecustomize.py`
(activation in every process), `CMakeLists.txt`, `install.sh`, `run_fast.sh`, `selftest/` (self-test and a small
reference case with output of Fortran GVEC v1.5.1), `lib/` and `bin/` (created by `install.sh`).

This is a C port of GVEC v1.5.1 (MIT license, Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma
Physics, see `LICENSE-GVEC.txt`).
