# Upstream version

This port follows GVEC **v1.5.1**:

- repository: <https://gitlab.mpcdf.mpg.de/gvec-group/gvec>
- tag `v1.5.1`, commit `a29d55d48776a135a1987cfb2026d001e3005957`
- license: MIT, Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma Physics (`LICENSE-GVEC.txt`)

pygvec 1.5.1 on PyPI (`pip install gvec==1.5.1`) is built from the same tag.

The working notes in `docs/design/` cite Fortran files and line numbers of this source tree as `upstream/src/...`
(for example `upstream/src/functionals/mhd3d/mhd3d_evalfunc.F90`), and Python files as `upstream/python/...`. A few
notes were written against the develop branch at commit `525f6491235dcfa08af5844019704edd77861cb5`;
`docs/design/design_v151_differences.md` lists what differs from v1.5.1 (nothing in the core numerics).

## Getting the source and the Fortran reference build

```bash
git clone https://gitlab.mpcdf.mpg.de/gvec-group/gvec.git ~/gvec_src
GVEC_SRC_GIT=~/gvec_src GVEC_UPSTREAM=~/gvec_v151 bash tools/build_v151.sh
```

`tools/build_v151.sh` checks out the tag as a worktree and builds the serial and the OpenMP executables with the
`gvec_config_release` preset. The serial build directory (`~/gvec_v151/build_serial`) is the `GVEC_F_BUILD` of the
tests. `tools/make_example_refs.sh` regenerates `testcases/` from the examples of that worktree, and
`tools/build_dbg.sh` builds the instrumented copy that writes the internal arrays used in the port
(`docs/design/dump_layer.md`).

Tools for finding where a result differs from Fortran (all take their paths from `tests/env.sh`):

| Tool | Use |
|---|---|
| `tools/compare_examples.sh [case...]` | run GVEC examples with Fortran and C, compare states and logs |
| `tools/dump_compare.sh <case> <iterations>` | run both with array dumps, compare every array |
| `tools/dump_first_diff.sh <case> <iterations>` | first dump iteration and arrays that differ |
| `tools/dump_where.sh <case> <array.itNNNNNN.bin>` | which elements of an array differ, and by how many ulp |
| `tools/asm_routine.sh <object> <routine> <file>` | disassembly of a routine of the Fortran build (to read which products gfortran fuses) |
| `tools/compare_pygvec_run.sh <example>` | `gvec.run` on the Fortran and the C backend, compare the results |
