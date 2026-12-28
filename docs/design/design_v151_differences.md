# GVEC v1.5.1 vs develop 525f649 (HEAD): differences relevant to the C port

Target: **v1.5.1** (`upstream_v151/`, 224c66d). Diffs in `upstream_diff/` are v1.5.1 -> HEAD: `-` lines are v1.5.1, `+` lines are HEAD.
Ranges below: `v151 L<start>,<len>` / `HEAD L<start>,<len>` taken from the hunk headers `@@ -v151 +HEAD @@`.
Categories: FB = FREE-BOUNDARY, NUM = FIXED-BOUNDARY NUMERICS (changes results or outputs), LOG = LOGGING-IO, PY = PYTHON-API, REF = REFACTOR-NO-EFFECT.

Scope note: only the five diffed files were compared. Other files (e.g. `pygvec/run.F90`, `analyze`, `restart`) are taken as identical per the task statement. The v1.5.1 Python run entry point was read directly (section 4).

## 1. Hunk tables

### 1.1 mhd3d_minimize.F90

| # | HEAD range | v151 range | Change | Cat |
|---|---|---|---|---|
| 1 | 30,10 | 30,10 | HEAD adds `max_dt` to `t_minimizer_vars` and `logUnit_open` flag (logical). v1.5.1 has neither. | FB / LOG |
| 2 | 131,5 | 131,4 | HEAD sets `vars%max_dt = dt_initial` in init. Used only by `update_boundary` (`MIN(dt*1.05,max_dt)`). | FB |
| 3 | 175,5 | 174,5 | HEAD sets `vars%logUnit_open=.FALSE.` in init (replaces a blank line). | LOG |
| 4 | 293,6 | 292,4 | HEAD sets `logUnit_open=.TRUE.` after the OPEN in `StartLogging`. | LOG |
| 5 | 337,8 | 334,4 | HEAD adds `USE Output_Vars (ProjectName,outputLevel)` and `GETFREEUNIT` to `Logging_MHD3D`. | LOG |
| 6 | 354,18 / 8 | 347,8 | HEAD adds local `fileString`, and in `Logging_MHD3D` re-opens `logMinimizer_<Project>_<level>.csv` (`STATUS='OLD', ACCESS='APPEND'`) if `.NOT.logUnit_open`. v1.5.1 always assumes the unit is open (it is, for a normal CLI run; the unit is only closed in `Free_minimizer`). | LOG / PY |
| 7 | 434,5 | 434,5 | `MinimizeMHD3D_descent(sf,abstol,maxIter_in)` (v1.5.1) vs `(..., logfinaliter_in)` (HEAD). | PY |
| 8 | 444,5 / 451,13 | 444,4 / 451,5 | HEAD adds optional `logfinaliter_in`, local `logfinaliter` (default TRUE). v1.5.1: no argument. | PY |
| 9 | 516,5 | 516,4 | **HEAD adds `vars%iter=vars%iter+1` before `EXIT` on convergence. v1.5.1 does not.** | NUM |
| 10 | 583,11 | 556,9 | HEAD wraps the final `Analyze`/`WriteState`/`writeSFLoutfile` in `IF(logfinaliter)`. v1.5.1: always executed (equals HEAD default). Inner logic `IF(lastoutputIter.NE.iter)` is unchanged, but it now sees `iter` without the +1. `writeSFLoutfile(..., MIN(iter,MaxIter))` also uses the unincremented `iter`. | NUM (via #9) / PY |
| 11 | 611,8 | 582,6 | `Free_minimizer`: HEAD frees `dofs(-3:1)` in the first loop and `temp_dofs(-1:1)` in a second loop. v1.5.1: single loop `i=-1,1` frees `dofs(i)` and `temp_dofs(i)`, so `dofs(-3)`, `dofs(-2)` are never freed. | REF (leak only) |

Note that v1.5.1 `Free_minimizer` still does `CLOSE(vars%logUnit)`. HEAD's python `minimize` also closes it explicitly. Not relevant for CLI.

### 1.2 mhd3d.F90

| # | HEAD range | v151 range | Change | Cat |
|---|---|---|---|---|
| 1 | 19,5 | 19,5 | HEAD `PUBLIC` adds `AddBoundaryPerturbation, Init_LA_from_Solution`. | PY |
| 2 | 34,5 | 34,4 | HEAD adds type-bound `update_boundary => update_boundary_MHD3D`. | FB / PY |
| 3 | 82,8 / 94,11 | 82,8 / 94,4 | `proposal_mn_max=(/2,0/)`, `proposal_*_sin_cos="_cos_"/"_sin_"/"_sin_"` are **initialised in the declaration** in v1.5.1 (Fortran: implies SAVE). HEAD assigns them on every `InitMHD3D` call after `par_Barrier`. Single CLI run: identical. Repeated Init in one process: v1.5.1 keeps the proposals of a previous VMEC/boundary-file init. | PY |
| 4 | 111,4 / 119,5 | 111,4 | HEAD reads `FreeBoundary = GETLOGICAL("FreeBoundary",Proposal=.FALSE.)` right after `doCheckAxis`. In v1.5.1 the key `FreeBoundary` is not read (an input file that sets it would be reported as unused by `IgnoredStrings`). | FB |
| 5 | 304,5 / 320,5 / 331,7 / 372,4 | same | blank lines only around `X1_BC_type`/`X2_BC_type`/axis read. | REF |
| 6 | 419,4 / 433,13 | 419,4 | HEAD: `X1pert_b`/`X2pert_b` allocated if `boundary_perturb .OR. FreeBoundary`, and `CALL InitFreeBoundary(sf)` if `FreeBoundary`; both before reading `boundary_perturb_type`. v1.5.1: allocation happens inside `IF(boundary_perturb)` (hunk 7). Same result without free boundary. | FB |
| 7 | 431,7 / 454,6 | 431,7 | HEAD removes the `ALLOCATE(X1pert_b..)` from the `IF(boundary_perturb)` block (moved up, see 6). | REF |
| 8 | 475,105 | 475,4 | HEAD adds whole `InitFreeBoundary` (GETs `free_boundary_*`, builds `free_b_minimizer`, `Bext_squared`, `Force_b_*`, `Precond_b_*`, `mode_scale_*`). Absent in v1.5.1. | FB |
| 9 | 586,5 | 586,5 | blank/context only. | REF |
| 10 | 711 (SUBROUTINE line) | 711 | `InitSolutionMHD3D(sf)` (v1.5.1) vs `(sf,RestartFile_in,do_WriteState_in)` (HEAD). | PY |
| 11 | 723,6 / 730,30 | 723,4 / 730,12 | HEAD adds `doRestart_local`, `RestartFile_local`, `do_WriteState` (default TRUE), picks restart from argument or from `doRestart/RestartFile`. v1.5.1 uses module `doRestart`, `RestartFile` directly. Identical for CLI. | PY |
| 12 | 774,7 | 774,7 | comments only on `dofs(-1..-3)%set_to`. | REF |
| 13 | 800,17 | 800,8 | HEAD adds second `dofs(-3)%set_to(dofs(0))` **after** the Jacobian check ("initial valid solution"), and wraps `WriteState(dofs(0),0)` and `Analyze(0,..)` in `IF(do_WriteState)` (default TRUE). v1.5.1: `dofs(-3)` is set only once, before the checks (line 776-778); `WriteState(0)` and `Analyze(0)` unconditional. `dofs(0)` is not modified by the check, so `dofs(-3)` has the same values. | REF (verify) / PY |
| 14 | 1339,100 | 1339,4 | HEAD adds `update_boundary_MHD3D` (free boundary update, uses `max_dt`). | FB |
| 15 | 1440,5 / 1446,4 / 1454,2 / 1461,20 | 1440,5 / 1446,3 / 1454,1 / 1461,6 | `MinimizeMHD3D(sf,dt_in)` (v1.5.1) vs `(sf,dt_in,logfinaliter_in,maxIter_in,minimize_tol_in)` (HEAD). v1.5.1 always calls `minimizer%minimize(minimize_tol, maxIter)`; module values used. | PY |
| 16 | 1537,14 | 1537,4 | HEAD `FinalizeMHD3D` deallocates `Bext_squared, Force_b_*, Precond_b_*, mode_scale_*, free_b_minimizer`. | FB |

### 1.3 mhd3d_evalfunc.F90

| # | HEAD range | v151 range | Change | Cat |
|---|---|---|---|---|
| 1 | 21,5 | 21,5 | HEAD exports `chiPrime_GP` (used by python `set_iota`). | PY |
| 2 | 69,14 | 69,4 | HEAD adds module arrays `X1_boundary, X2_boundary, X?_prefactor_spec_cond, dX?_dthet_boundary`. | FB |
| 3 | 109,5 / 150,9 | 109,5 / 150,4 | `FreeBoundary` import and allocation of boundary arrays in `InitializeMHD3D_evalFunc`. | FB |
| 4 | 247,5 / 290,11 | 247,5 / 290,4 | `EvalAux` evaluates boundary X1/X2 and theta derivatives if `FreeBoundary`. | FB |
| 5 | 558,5 / 583,6 / 868,10 | 558,4 / 583,4 / 868,4 | `EvalForce`: `F_b_X1/F_b_X2` locals, and after the X1 reduction: `Force_b_X? = F_MHD3D%X?(nBase,:)+F_b_X?` from `EvalBoundaryForce` if `FreeBoundary`. Position is before `apply_precond`. | FB |
| 6 | 1112,7 / 1130,8 / 1143,23 / 1285,9 / 1305,8 / 1323,1 / 1368,9 / 1388,8 / 1403,5 | same, shorter | `BuildPrecond`: free-boundary `DX1_nn/DX2_nn` terms and `Precond_b_X1/2`. Stray removal of a blank line before `DEALLOCATE(P_BCaxis,P_BCedge)`; blank lines elsewhere. `USE hmap` added. No change when `FreeBoundary=.FALSE.` | FB / REF |
| 7 | 1552,87 | 1552,4 | HEAD adds `EvalBoundaryForce` (spectral condensation + external field). | FB |
| 8 | 1700,13 | 1700,4 | Finalize deallocations for boundary arrays. | FB |

### 1.4 mhd3d_vars.F90

| # | HEAD range | v151 range | Change | Cat |
|---|---|---|---|---|
| 1 | 21,5 | 21,4 | `USE MODgvec_free_b_minimizer_base, ONLY: c_free_b_minimizer` (module dependency, not needed by the C port). | FB |
| 2 | 98,29 | 98,4 | New globals: `Bext_squared, FreeBoundary, Force_b_X1/2, Precond_b_X1/2, precond_boundary, beta1, beta2, free_b_minimizer_type, free_b_minimizer, Fnorm_X?_b_IP/modes, epsilon_spectral, Q_spectral, spectral_width, xnorm_fb, gnorm_fb, mode_scale_X1/2`. | FB |

Consequence: in v1.5.1 `FreeBoundary` does not exist, so every `IF(FreeBoundary)` is implicitly FALSE and the C port needs no free-boundary code.

### 1.5 pygvec/state.F90

| # | HEAD range | v151 range | Change | Cat |
|---|---|---|---|---|
| 1 | 74,13 | 74,8 | `InitSolution()` (v1.5.1) vs `InitSolution(RestartFile_in, do_WriteState_in)`. | PY |
| 2 | 91,5 / 97,20 | 91,5 / 97,19 | **HEAD comments out `ProjectName='POST_'//TRIM(StateFile(1:INDEX(StateFile,'_State_')-1))` in `ReadState`.** v1.5.1 executes it, so after `readstate` all later output files (logMinimizer, state files, SFL) are named `POST_<prefix>_...`. Note: if `'_State_'` is not in the name, `INDEX=0` gives `StateFile(1:-1)` (zero-length) and ProjectName becomes `POST_`. | PY / NUM (file names) |
| 3 | 102,356 | 102,19 | `minimize(dt_in)` (v1.5.1) vs `minimize(dt_in,logfinaliter,maxIter_in,minimize_tol)` (HEAD) plus `CLOSE(logUnit)`, `logUnit_open=.FALSE.`, `FLUSH(UNIT_stdOut)`. | PY / LOG |
| 4 | same hunk | same | New in HEAD: `set_Bext_squared, update_boundary, get_iterations, get_dt, set_dt, get_free_boundary_dt, set_free_boundary_dt, get_free_boundary_max_dt, set_free_boundary_max_dt, reset_descent, get_minimize_tol, get_outputlevel, get_X1_n_modes, get_X2_n_modes, get_spectral_width, get_gnorm, get_xnorm, get_boundary_forces, save_statefile, get_iota, set_iota, reset_LA, get_angle_integration_points, get_Fnorm_boundary`. | PY / FB |
| 5 | 1116,5 / 1144,5 / 1234,5 / 1320,5 / 1347,5 | same minus 1 | Removal of a blank line before several `!====` separators. | REF |

## 2. Differences that change results or outputs of a FIXED-BOUNDARY CLI run (which_hmap=21, PrecondType=1, default minimizer, FreeBoundary absent)

Only the first item changes numbers or file names in a plain `gvec` run. The others matter for the python path or are listed to close the question.

1. **Convergence exit does not increment `iter` (mhd3d_minimize #9).** v1.5.1 behaviour to implement:
   ```
   if deltaW <= dW_allowed*W0:
       if all(Fnorm <= abstol):
           Logging(quiet=False)
           print "==>Iteration finished, |force| in relative tolerance"
           EXIT                       # no iter += 1
       iter += 1 ...
   ```
   Effects: (a) the final `Analyze(min(iter,maxIter),..)` and `WriteState(dofs(0), min(iter,maxIter))` use `iter` that is 1 lower than HEAD, so the state file name `..._State_<level>_<iter:I8.8>.dat` and its `iteration` header field differ by one from HEAD; (b) the same fileID goes to `writeSFLoutfile`; (c) the `lastoutputIter.NE.iter` test compares the unincremented `iter`. Consequence: when convergence occurs on an iteration with `iter == lastoutputIter` (that is, the previous accepted iter already wrote a periodic state at that number), v1.5.1 skips the final state write, while HEAD (iter+1) writes it. The state contents are the same `dofs(0)` either way (the accepted `temp_dofs(1)` is not copied on convergence).
   The `Logging(.FALSE.)` call at convergence writes the CSV line with the same `iter` as HEAD (HEAD increments after logging).
   If the loop ends by `maxIter` instead, `iter` is not touched in either version: identical.
2. **Final output is unconditional** (mhd3d_minimize #8, #10): equals HEAD with default `logfinaliter=TRUE`. Implement without a flag. The early `RETURN` after 130 step decreases (no final output) is unchanged.
3. **Initial state output**: `WriteState(dofs(0),0)` and `Analyze(0,..)` unconditional (mhd3d #13). Same as HEAD default.
4. **`dofs(-3)` set once** (mhd3d #13): `dofs(-3)` is copied from `dofs(0)` before the `EvalEnergy` Jacobian check only. Since `dofs(0)` is unchanged by the check and `set_to` copies `W_MHD3D`, one difference is possible: `dofs(-3)%W_MHD3D` is the value before `dofs(0)%W_MHD3D=EvalEnergy(...)` was stored, if the order in v1.5.1 is `set_to` then `EvalEnergy`. `dofs(-3)%W_MHD3D` is only used after a Jacobian rejection (`dofs(0)=dofs(-3)`), after which `ResetDescent` recomputes W0 from `EvalEnergy`. Expected no effect on numbers; **implement per v1.5.1 (copy before the check) and verify with a run that triggers a Jacobian rejection if one is available.** Check the v1.5.1 source L776-L800 when porting.
5. **`ReadState` project name** (state #2): only for the python/`readstate` path (`POST_` prefix on output names). Not used by the CLI `gvec` run (which restarts via `RestartFromState` in `InitSolution`, not through `pygvec/state.F90`).
6. **Proposal defaults** (mhd3d #3): identical on a first call. Only relevant when `InitMHD3D` is called more than once per process (python `State` rebinding). A C port with a re-entrant init should reset them each time (HEAD behaviour) or reproduce the SAVE semantics (v1.5.1); choose HEAD, since SAVE is a bug.
7. `FreeBoundary` key not read (mhd3d #4): a fixed-boundary input file containing `FreeBoundary=F` gives an "unused parameter" warning in v1.5.1 and not in HEAD. Warning count may differ ("WITH n WARNINGS").
8. Nothing in `EvalForce/EvalEnergy/EvalAux/BuildPrecond/ApplyPrecond` changes numerically for fixed boundary (all HEAD additions are guarded by `FreeBoundary`). `PrecondType=1` path identical.

## 3. Design-note statements that do not hold for v1.5.1

Line numbers in the notes refer to HEAD (525f649) and are shifted in v1.5.1 (see hunk ranges above). Only content statements are listed.

**design_driver_minimize.md**
- Step 9 (L24-34): `dofs(-3)=dofs(0)` "initial valid solution" after the Jacobian check, and `If do_WriteState` for `WriteState`/`Analyze`. In v1.5.1 `dofs(-3)` is copied only once before the check; `do_WriteState` does not exist; both calls are unconditional.
- Step 9: `InitSolutionMHD3D` L711-819 signature has optional `RestartFile_in, do_WriteState_in`; v1.5.1 has none.
- Step 11 (L36): `MinimizeMHD3D` takes `maxIter_in`, `minimize_tol_in`, `logfinaliter_in` and calls `minimizer%minimize(tol,maxIter,logfinaliter_in)`. v1.5.1: `minimize(minimize_tol, maxIter)` with no `logfinaliter`.
- Sec. 2.3 convergence block: "`iter += 1; break`" (pseudo-code line "iter += 1" before `break`). **v1.5.1 has no `iter += 1` there.** The comment "output check below is skipped" stays true.
- Sec. 2.3 final block (L172-174): `if logfinaliter:` guard is absent in v1.5.1 (always true).
- Sec. 2.1/L57: `logUnit_open=F` init: no such field in v1.5.1. The logging code in v1.5.1 never re-opens the file. Statement about `max_dt` / `vars%max_dt` (if present in sec. 2.1) does not hold.
- Step 13 (L39): "FinalizeMHD3D ... closes the CSV unit" holds (via `Free_minimizer`). Free loop: HEAD frees `dofs(-3:1)`; v1.5.1 `dofs(-1:1)` only (no behavioural impact).
- Line refs `MIN:219, 492, 516-519, 532, 564, 569` are HEAD lines. In v1.5.1 after hunk #3 onwards they are shifted by -1 to -3 (e.g. the `EXIT` line is 516-518, final output hunk starts at L556 instead of L583).

**design_mhd3d_evalfunc_B.md**
- L25: "`M3:1390` in the free-boundary outer loop (`EvalForce(...,.TRUE.,...)`)": does not exist in v1.5.1.
- L22-24: `M3:809` call after init: exists, but line moved (about L800-808 in v1.5.1 and no `do_WriteState` guard).
- L166: `free_boundary_precond_boundary` (M3:532, 568-590, 1393-1397): v1.5.1 does not read this key, no `Force_b`, `Precond_b`.
- Sec. 5, L163: `PrecondType` read at `M3:109`: line number correct in v1.5.1 (first read is before the HEAD insertion at L119).
- L267-268 table row 14 `MIN:535` shifted by about -1 to -3 in v1.5.1.
- Any BuildPrecond/EvalForce statement mentioning `DX1_nn`, `DX2_nn`, `Precond_b_*`, `Force_b_*`, `Bext_squared` is HEAD-only.

**design_mhd3d_evalfunc_A.md**
- Statements about `EvalAux` evaluating `X1_boundary, dX1_dthet_boundary` etc., or exports of `chiPrime_GP` / `FreeBoundary` in `InitializeMHD3D_evalFunc` (if mentioned): HEAD-only. The `PUBLIC` list in v1.5.1 does not contain `chiPrime_GP`.
- No other statements found affected (the fixed-boundary numerics are unchanged).

**design_mhd3d_init.md**
- `InitMHD3D` "M3D L50-497": in v1.5.1 the routine ends at ~L475 (HEAD adds 22 lines before `InitFreeBoundary`). Line refs after L111 are shifted.
- Statements that `proposal_*` are assigned on every call (`proposal_mn_max=(/2,0/)`, `_cos_/_sin_/_sin_`) do not hold: in v1.5.1 they are declaration initialisers (SAVE).
- Any statement that `FreeBoundary` is read, that `X1pert_b/X2pert_b` are allocated when `boundary_perturb .OR. FreeBoundary`, or that `InitFreeBoundary` (M:499) is called: not in v1.5.1. `X1pert_b/X2pert_b` are allocated only inside `IF(boundary_perturb)`.
- `new_minimizer (M3D L484)` and `InitializeMHD3D_EvalFunc (L493)` are shifted by about -22.

**design_mhd3d_initsol.md**
- L6: out-of-scope list `InitFreeBoundary (M:499)`, `update_boundary_MHD3D (M:1341)`, `MinimizeMHD3D (M:1442)`, `FinalizeMHD3D (M:1489)`: first two do not exist in v1.5.1; the others are shifted.
- Row 1 (L13): `InitSolutionMHD3D(sf,RestartFile_in,do_WriteState_in)` M:711-819 does not hold: `InitSolutionMHD3D(sf)`, range ends about L808. Row 1a: restart uses the module `doRestart`/`RestartFile`.
- Row 1g/1i (L21-22): "dofs(-3)=dofs(0); WriteState(dofs(0),0)" as separate step after the check: in v1.5.1 no second `dofs(-3)` copy; `WriteState` and `Analyze` unconditional.
- L32: proposals "`proposal_mn_max=(/BFF%m_max,BFF%n_max/)`" is still right, but the "symmetric: defaults from InitMHD3D" statement relies on per-call reset (see init note).
- L91 (`boundary_perturb` allocation of `X1pert_b`): still right for v1.5.1; the allocation is inside the `IF(boundary_perturb)` block.
- M: line numbers after M:111 are shifted by 0 to -100 in v1.5.1 (e.g. `AddBoundaryPerturbation` is at about M:1242 in v1.5.1 since the hunk adding `InitFreeBoundary` is above it: the note's lines of 475+ are HEAD).

**design_lambda_solvar_profiles.md**
- L130: `X1pert_b, X2pert_b` listed as always-present module variables: in v1.5.1 allocated only if `boundary_perturb`. No other statement affected. `Init_LA_from_Solution` being PUBLIC is HEAD only (python `reset_LA`).
- References to `chiPrime_GP` being publicly accessible: HEAD only.

**design_pygvec_state.md**
- Everything about `ReadState` not setting `ProjectName` (comment line) does not hold: v1.5.1 sets `ProjectName='POST_'//...`.
- `InitSolution(RestartFile_in, do_WriteState_in)`, `minimize(dt_in, logfinaliter, maxIter_in, minimize_tol)`, `CLOSE(logUnit)` after minimize, `FLUSH(UNIT_stdOut)`: HEAD-only.
- Any wrapper from the list in 1.5 #4 (`set_Bext_squared, update_boundary, get_iterations, get_dt, set_dt, ...`): not in v1.5.1.
- Line numbers: v1.5.1 `state.F90` is about 355 lines shorter in front of `select_base_dofs` (v1.5.1 L119), so all HEAD line refs beyond L113 are off by about 355 until the end of the HEAD-added block; later refs differ by 1-5.

**design_sfl_boozer.md**
- L10: uses globals "functional%minimizer%vars%dofs(0)%{X1,X2,LA}": holds. `get_boozer`/`init_boozer`/`find_pest_angles_2d` are unchanged (diff only removes blank lines before `get_boozer`, `find_pest_angles_2D`). No content statements broken; only line numbers shift by -1 per hunk after HEAD L1116 and by about -355 for those after the HEAD-added block.

I could not grep line-level statements in each note beyond the routine-name matches above (time limit). Re-check each note against the shifted line numbers when porting.

## 4. v1.5.1 Python side interface

`python/gvec/core/run.py`
- `fortran_run` (L1266-1295 area): `_binding.redirect_abort()`, then inside `catch_gvec_errors()`: `_run.start_rungvec(str(parameterfile), restartfile_in=restartfile, comm_in=MPIcomm)`. On exception: `_run.cleanup()`. Before the call, it unbinds a bound state (`gvec.core.state._binding.bound_state.unbind()`). Only these two `_run` functions are called. Fortran side (`pygvec/run.F90`) is not in the diffs, so assumed identical.

`core/state/_binding.py`
- `_state.init(parameterfile.name)`; then `_state.readstate(statefile)` **or** `_state.initsolution()` (no arguments); `_state.finalize()`; attributes `_state.initialized`, `_run.initialized`, `_run.cleanup()`.

`core/state/_properties.py`
- `_state.nfp`, `_state.get_integration_points_num(quantity)`, `_state.get_integration_points(quantity, r_GP, r_w)` (returns `t_w, z_w`), `_state.get_sgrid_nelems()`, `_state.get_sgrid_positions(s_pos)`, `_state.get_mn_max(quantity)`.

`core/state/_evaluate.py`
- `evaluate_base_tens`, `evaluate_base_list_tz`, `evaluate_base_list_tz_all`, `evaluate_base_list_stz_all`, `evaluate_base_tens_all`, `evaluate_hmap`, `evaluate_hmap_only`, `evaluate_hmap_derivs`, `evaluate_metric_derivs`, `evaluate_jac_h_derivs`, `evaluate_profile`, `evaluate_rho2_profile`.

`core/state/_sfl.py`
- `_state.get_integration_points_num("LA")`, `_state.init_boozer(...)`, `_state.get_boozer(sfl_boozer)`, `_state.evaluate_boozer_list_tz_all(...)`, `_state.find_pest_angles_2d(...)`.

(`_class.py` and `util.py` were not grepped for `_state.` calls; they matched nothing.)

v1.5.1 `pygvec/state.F90` routine list (from grep): `Init, InitSolution, ReadState, minimize, select_base_dofs, select_base, evaluate_base_select, get_integration_points_num, get_integration_points, get_sgrid_nelems, get_sgrid_positions, get_modes, get_mn_max, get_mn_IP, get_s_nBase, get_s_IP, evaluate_base_list_tz(_all), evaluate_base_list_stz_all, evaluate_base_tens(_all), evaluate_hmap(_pw), evaluate_hmap_only(_pw), evaluate_metric_derivs, evaluate_hmap_derivs, evaluate_jac_h_derivs, evaluate_profile, evaluate_rho2_profile, init_boozer, get_boozer, find_pest_angles_2D, evaluate_boozer_list_tz_all, ...`.

**In HEAD's state.F90 but absent in v1.5.1** (from state.diff): `set_Bext_squared, update_boundary, get_iterations, get_dt, set_dt, get_free_boundary_dt, set_free_boundary_dt, get_free_boundary_max_dt, set_free_boundary_max_dt, reset_descent, get_minimize_tol, get_outputlevel, get_X1_n_modes, get_X2_n_modes, get_spectral_width, get_gnorm, get_xnorm, get_boundary_forces, save_statefile, get_iota, set_iota, reset_LA, get_angle_integration_points, get_Fnorm_boundary`. Python in v1.5.1 never calls any of them.

**Present in v1.5.1, absent in HEAD:** none (no routine was removed). Signature differences: `InitSolution` (0 args vs 2 optional), `minimize` (1 vs 4 optional args). `ReadState` body differs (ProjectName).

For the port: a C driver needs only the CLI path (`gvec` executable: `InitMHD3D`, `InitSolution`, `Minimize`). The python-facing evaluation routines are separate from the minimizer and are unaffected by the diff.
