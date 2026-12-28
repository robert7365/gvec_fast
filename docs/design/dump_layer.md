# Fortran dump layer (instrumented GVEC v1.5.1)

Purpose: write intermediate arrays of the Fortran GVEC v1.5.1 run to binary files, so each C routine can be checked against the Fortran on the same input, one routine at a time.

## Build

| Item | Location |
|---|---|
| Pristine source | `~/gvec_v151` (git worktree of tag v1.5.1, commit a29d55d). Never modified. |
| Instrumented copy | `~/gvec_dbg`, created and patched by `tools/build_dbg.sh` |
| Patch script | `tools/patch_dbg.py`: regenerates each patched file from the pristine source; every anchor must match exactly once, otherwise it aborts. Only adds `CALL dump_*` lines (marked `!DBG`). |
| Dump module | `tools/dbg_dump.F90`, copied to `~/gvec_dbg/src/globals/dump.F90` |
| Executable | `~/gvec_dbg/build_serial/bin/gvec` (serial, same flags as the reference: `-O3 -march=native -fdefault-real-8 ...`) |
| Verification | `tools/test_dbg.sh`, `tools/st_dbg.sh` |

`build_dbg.sh` runs with `nice -n 19` and `-j2`.

## Verified (25 December 2026)

- With dumps off, the instrumented build gives results bit-identical to `~/gvec_v151/build_serial/bin/gvec` on `lr_init` and `hr_bspl10`. That covers state files and the logMinimizer CSV, compared with `compare.py --rtol 0 --atol 0`.
- Two dump runs of `hr_bspl10` give byte-identical dump files (285 files).
- Dumped `W` and `iter_scalars` agree with the logMinimizer CSV.
- Run time with dumps on: about 12 s against 11.5 s without, for `hr_bspl10` under load.

Bug fixed during verification: gfortran `NEWUNIT=` returns negative unit numbers, so the original failure test `u<0` skipped all data writes. Failure is now signalled by `u=0`.

## Use

```
GVEC_DUMP_DIR=/tmp/dump_x  GVEC_DUMP_ITERS=0,1,2,10  OMP_NUM_THREADS=1  ~/gvec_dbg/build_serial/bin/gvec parameter.ini [restart.dat]
```

| Variable | Meaning |
|---|---|
| `GVEC_DUMP_DIR` | Output directory, which must exist. If it is unset or empty, nothing is dumped. |
| `GVEC_DUMP_ITERS` | Comma list of iteration tags to dump. The default is `0,1,2,10`. `all` dumps every iteration (see the size warning). |

**Iteration tag.** The tag is set to `vars%iter` at the start of each pass of the minimizer loop and starts at 0. Everything before the loop is tagged 0: initialisation, the first `EvalAux`/`EvalEnergy`/`EvalForce`, and the minimizer reset. Inside a pass, the `iter_*` dumps are written after a step is accepted, at which point `vars%iter` is already the tag plus 1. So `iter_scalars.it000001.bin` holds the state after the step that started at iteration 1, which is CSV row 2.

**Repeated names.** If one name is dumped more than once with the same tag, the second and later files get `_2`, `_3`, ... before `.it`. Examples are `EvalAux` being called in init, in reset and in the step, and `EvalForce` being called more than once. `index.txt` lists the files in write order with the routine tag.

**Size.** At high resolution (M6 N16, 5 elements: `mn_IP=9625`, `nGP=40`, 429 modes) one `aux_*` array is 3 MB. Tags 0,1,2 of `hr_bspl10` give 619 MB. Use few iterations.

## Dump points

The shapes below are Fortran shapes from `hr_bspl10`.

| Name | Routine (anchor) | Shape | Content |
|---|---|---|---|
| `init_X1`, `init_X2`, `init_LA` | `InitSolutionMHD3D`, before `JacCheck=2; InitProfilesGP` | (nBase, modes) = (10,429), (10,428) | initial solution after the boundary, axis and lambda init |
| `init_X1_a`, `init_X2_a`, `init_X1_b`, `init_X2_b` | same | (modes) | axis and boundary Fourier coefficients |
| `aux_*` (35 arrays) | end of `EvalAux` | (mn_IP, nGP) = (9625,40) | values at the integration points: `X1_IP_GP`, `X2_IP_GP`, `dX1_ds`, `dX2_ds`, `dX1_dthet`, `dX2_dthet`, `dX1_dzeta`, `dX2_dzeta`, `dLA_dthet`, `dLA_dzeta`, `J_h`, `g_tt`, `g_tz`, `g_zz`, `Jh_dq1`, `Jh_dq2`, `gtt_dq1`, `gtt_dq2`, `gtz_dq1`, `gtz_dq2`, `gzz_dq1`, `gzz_dq2`, `g_t1`, `g_t2`, `g_z1`, `g_z2`, `Gh11`, `Gh22`, `J_p`, `detJ`, `b_thet`, `b_zeta`, `sJ_bcov_thet`, `sJ_bcov_zeta`, `bbcov_sJ` |
| `energy_W` | `EvalEnergy`, after the reduction | scalar | W_MHD3D |
| `force_raw_X1/X2/LA` | `EvalForce`, after reduction and `applyBCtoRHS`, before `ApplyPrecond` | (nBase, modes) | unpreconditioned force |
| `force_X1/X2/LA` | end of `EvalForce` | (nBase, modes) | final (preconditioned) force |
| `precond_Dbuf` | `BuildPrecond`, after `par_AllReduce(D_buf)` | (nGP, 13) | the 13 radial integrands (column order in `design_mhd3d_evalfunc_B.md` §2) |
| `precond_X1_q_mode1`, `precond_X2_q_mode1`, `precond_LA_q_mode1` | `BuildPrecond`, before factorisation | (3·deg+1, nBase) = (16,10) | LAPACK band array of the first mode, after assembly and BC rows |
| `iter_X1`, `iter_X2`, `iter_LA` | minimizer, after an accepted step | (nBase, modes) | `dofs(0)` after the step |
| `iter_scalars` | same | (7) | `dt, tau_bar (0 for plain GD), W, Fnorm(1:3), deltaW` |
| `iter_reject` | minimizer, on rejection | int scalar | 1 = Jacobian, 2 = dW |

## Reading and comparing

```
~/gvec_env/bin/python tools/gvecdump.py list <dir>
~/gvec_env/bin/python tools/gvecdump.py show <dir>/<file>.bin [--n 10]
~/gvec_env/bin/python tools/gvecdump.py compare <ref_dir> <test_dir> [--rtol 1e-12] [--atol 1e-14] [--only 'aux_*.it000000.bin']
```

`compare` reports, for each file, the norm-wise relative error `max|a-b| / max|a|`, which is the pass criterion, and the largest element-wise relative error, which is only informational. It fails on missing files, shape mismatches and different integer arrays. The C port will write the same format. A C writer with the same header is the only requirement.

Final outputs (state files, CSV) are compared with `tools/compare.py <dirA> <dirB>` or `tools/compare.py <fileA> <fileB>`.

## Caveats

- The dumps come from the serial build. OpenMP builds with 4 or more threads differ at the 1e-15 level (reduction order).
- Points are anchored on v1.5.1 code text. A different GVEC version needs new anchors, and `patch_dbg.py` stops with a clear error if one is missing.
- Basis-level arrays (sbase/fbase tables, the hmap frame) are not dumped yet. Add them in `patch_dbg.py` when the C basis code is tested (planned in Phase 2). The design notes list candidate points.
