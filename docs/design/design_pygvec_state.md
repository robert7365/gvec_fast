# Design: pygvec State / Run / Binding wrappers and the Python shim

Scope: `src/pygvec/{state,run,binding}.F90` (BiotSavart and Boozer/SFL excluded), `python/gvec/lib.py`, `core/state/{_binding,_class,_evaluate,_properties}.py`, `errors.py`, plus the `_state.*` calls in `core/minimize.py` and `core/run/free_boundary.py`.
Pinned upstream is read-only. Line numbers below are from the pinned files. `_lib.py` (f90wrap output) was only grepped, so argument types are inferred from the Fortran signatures plus the call sites.

Conventions: `wp` = REAL(8). `state.F90` uses bare `REAL`, which only equals `wp` if the build uses `-fdefault-real-8` (see Open questions). Fortran arrays are column-major. f90wrap lowercases routine names, so `get_X1_n_modes` becomes `get_x1_n_modes` in Python.

---

## 1. Interface inventory

### 1.1 Names imported by Python from `gvec.lib` (lib.py:16-31)

| Python alias | Fortran module | Used in |
|---|---|---|
| `_binding` | `MODgvec_py_binding` | `_binding.py:29,84,96`, `_class.py:122-123` |
| `_run` | `MODgvec_py_run` | `_binding.py:75-77` (only `initialized` and `cleanup()`) |
| `_state` | `MODgvec_py_state` | all of section 1.3 |
| `_globals` | `MODgvec_Globals` | `_binding.py:99` (`maxlen`), `lib.py:31` |
| `_sfl_boozer`, `_biotsavart` | other agents / skipped | imported only |
| `t_sfl_boozer`, `c_rProfile`, `t_rProfile_poly`, `t_rProfile_bspl`, `t_fBase` | derived-type classes from `_lib.Modgvec_*` | `_class.py:15` (type hint), `_binding.py:156`, `minimize.py:207-209` |

`_lib` also exposes the other Fortran modules wrapped by f90wrap. This document covers only the names above.

### 1.2 `_binding` and `_run` and `_globals`

| Module.name | Python call site | Args (dtype/shape) | Returns | Side effects |
|---|---|---|---|---|
| `_binding.redirect_abort()` | `_binding.py:84` | none | none | Sets `RaiseExceptionPtr => f90wrap_abort`, `print_backtrace=.FALSE.`. After this, `abort()` raises a Python `RuntimeError` instead of `ERROR STOP 2`. |
| `_binding.redirect_stdout(filename)` | `_binding.py:96` | `str` (assumed-length CHARACTER; a `Path` is passed) | none | `CLOSE(Unit_stdOut)`, then `OPEN(Unit_stdOut, FILE=filename, POSITION='APPEND')`. Aborts on failure. Unit 6 stays closed and now means "that file". |
| `_binding.flush_stdout()` | `_binding.py:29` (alias), `_class.py:123` | none | none | `FLUSH(Unit_stdOut)`. Aborts if the flush fails. |
| `_run.initialized` | `_binding.py:75` | module LOGICAL (read) | bool | Read as attribute. |
| `_run.cleanup()` | `_binding.py:77` | none | none | Frees `rungvec::functional`, then `FinalizeAnalyze/Output/Restart/ReadIn`, `par_finalize`, `initialized=F`, `n_warnings_occured=0`. |
| `_run.start_rungvec(parameterfile, restartfile_in, comm_in)` | **not called by Python** (grep over `python/gvec`) | `str`, optional `str`, optional int | none | Runs the stand-alone driver. Only `cleanup` and `initialized` are needed by the shim. A `start_rungvec` stub is recommended but optional. |
| `_globals.maxlen` | `_binding.py:99`, `lib.py:31` | PARAMETER read | int = 16384 | Python checks parameter-file lines against it. |

No `fortran_run` symbol exists in `core/run/run.py` (grep found none). `core.run` reaches Fortran only through `State`/`MinimizationState` (`_state.*`), plus `_state.get_spectral_width()` at `free_boundary.py:220`.

### 1.3 `_state` module variables

| Name | Type | Python site | Notes |
|---|---|---|---|
| `_state.initialized` | LOGICAL | `_binding.py:78,134,147,164` | Set `.TRUE.` as the last line of `Init`. Set `.FALSE.` in `Finalize`. If `Init` aborts, it stays false while `functional` may be allocated. |
| `_state.nfp` | INTEGER | `_properties.py:25` | `= X1_base%f%nfp`, set in `Init`. Initial value 0. |

### 1.4 `_state` routines called from Python

"Out" arrays are allocated by the Python caller and filled in place. f90wrap/f2py rules: `intent(out)` scalars are returned; arrays come from the caller. Order is column-major (`order="F"` in Python).

**Lifecycle and I/O**

| Routine | Call site | Args | Returns | Side effects |
|---|---|---|---|---|
| `init(parameterfile)` | `_binding.py:111` | `str`, file name relative to cwd (`chdir(rundir)`) | none | Heavy init, see section 2. Reads the parameter file. |
| `initsolution(RestartFile_in, do_WriteState_in)` | `_binding.py:117,126` | `str` (CHARACTER(255), optional; a `Path` is passed at 117), `bool` optional (kw `do_writestate_in=False`) | none | Initializes the solution from the parameter file (no restart) or from a statefile (minimize mode). |
| `readstate(statefile)` | `_binding.py:123` | `str`/`Path` (CHARACTER(255), no INTENT) | none | Loads dofs from a state file. Sets `outputLevel=outputLevel_r`. |
| `finalize()` | `_binding.py:162` | none | none | Frees `functional`, finalizes the sub-systems, `initialized=F`, prints a footer. |
| `save_statefile()` | `minimize.py:194` | none | none | `Analyze(iter, dofs(0), force(0))` then `WriteState(dofs(0), iter)`. Writes files into cwd. |

**Minimizer control and accessors**

| Routine | Call site | Args | Returns | Side effects |
|---|---|---|---|---|
| `minimize(dt_in, logfinaliter, maxIter_in, minimize_tol)` | `minimize.py:189` | `float|None`, `bool`, `int|None`, `float|None`; `None` is treated as absent (OPTIONAL) | none | Runs `functional%minimize`. Afterwards closes `minimizer%vars%logUnit`, sets `logUnit_open=F`, prints the timing line. |
| `update_boundary(dt, reset_minimizer, blend_depth)` | `minimize.py:737` | `float`, `bool`, `float` (kw, optional) | `dt_out` (**never assigned in Fortran**, Python ignores it) | Free-boundary step: `functional%update_boundary`. |
| `set_bext_squared(Bext_squared_in)` | `minimize.py:694` | 1D float64 `(mn_IP)` | none | `Bext_squared = in`. Auto-allocation via Fortran assignment. |
| `get_boundary_forces(m, n, forces)` | `minimize.py:712` | `int32(M)`, `int32(M)`, `float64(M)` in/out, `M = X1_modes + X2_modes` | none (filled in place) | Entries `[:X1modes]` come from `Force_b_X1` with X1 (m,n). `[X1modes:]` come from `Force_b_X2` with X2 (m,n). |
| `get_Fnorm_boundary()` | `minimize.py:719` | none | `float64(6)` | `sqrt([Fnorm_X1_b_IP, Fnorm_X1_b_modes, Fnorm_X2_b_IP, Fnorm_X2_b_modes, Σ Force_b_X1², Σ Force_b_X2²])` |
| `get_gnorm()`, `get_xnorm()` | `minimize.py:724,730` | none | float | Reads `gnorm_fb`, `xnorm_fb`. |
| `get_iterations()` | `minimize.py:819` | none | int | `minimizer%vars%iter`, or 0 if the minimizer is not allocated. |
| `get_dt()` / `set_dt(dt)` | `minimize.py:235,246` | float | float / none | `minimizer%vars%dt`. `set_dt` aborts if the minimizer is not allocated. |
| `get_free_boundary_dt()` / `set_free_boundary_dt(dt)` | `minimize.py:253,266` | float | float / none | `free_b_minimizer%dt`. Aborts if unallocated. |
| `get_free_boundary_max_dt()` / `set_free_boundary_max_dt(dt)` | `minimize.py:273,286` | float | float / none | `free_b_minimizer%max_dt`. Aborts if unallocated. |
| `reset_descent()` | `minimize.py:227` | none | none | `functional%minimizer%reset()`. |
| `get_minimize_tol()` | `minimize.py:825` | none | float | Reads `MHD3D_Vars::minimize_tol`. |
| `get_outputlevel()` | `minimize.py:813` | none | int | Reads `Output_Vars::outputLevel`. |
| `get_spectral_width()` | `free_boundary.py:220` | none | float | Reads `MHD3D_Vars::spectral_width`. |
| `reset_LA()` | `minimize.py:291,493` | none | none | If `init_LA`, calls `Init_LA_from_Solution(dofs(0))`. Otherwise `dofs(0)%LA = 0`. |
| `set_iota(iota_fobj)` | `minimize.py:212` | `t_rProfile_bspl(knots, coefs)` or `t_rProfile_poly(coefs)` object, passed as `CLASS(c_rProfile), ALLOCATABLE, INTENT(IN)` | none | Deallocates and replaces `iota_profile`. Sets `chi_profile = antiderivative(iota)*Phi_edge`. Recomputes `chiPrime_GP(1:nGP)` from `X1_base%s%s_GP`. |
| `get_iota()` | `minimize.py:223` (**dead code**, preceded by `raise NotImplementedError`) | none | polymorphic profile object | Not needed by the shim. |

**Grid and basis queries** (`_properties.py`)

| Routine | Call site | Args | Returns |
|---|---|---|---|
| `get_integration_points_num(var)` | `:35` | `var` = `'X1'|'X2'|'LA'` | `(n_s, n_t, n_z)` = `(base%s%nGP, f%mn_nyq(1), f%mn_nyq(2))`. Aborts if `nGP /= SIZE(s_GP)`. |
| `get_integration_points(var, s_GP, s_w)` | `:37` | `var`, `float64(n_s)`, `float64(n_s)` filled in place | `(t_w, z_w)` = `(f%d_thet, f%d_zeta)` |
| `get_sgrid_nelems()` | `:43` | none | int `sgrid%nElems` |
| `get_sgrid_positions(s_pos)` | `:45` | `float64(nElems+1)` filled in place | none (`sgrid%sp`) |
| `get_mn_max(var)` | `:60` | `var` | `(m_max, n_max)` = `f%mn_max(1:2)` |
| `get_angle_integration_points(theta, ntheta, zeta, nzeta)` | `:75` | `float64(nt)`, int, `float64(nz)`, int. Filled with `X1_base%f%thet_IP`, `zeta_IP`. | none |
| `get_x1_n_modes()`, `get_x2_n_modes()` | `:81,86` | none | int `X{1,2}_base%f%modes` |

The Fortran also defines `get_modes`, `get_mn_IP` and `get_s_nBase`/`get_s_IP`. A grep of `python/gvec` found no Python caller (`_properties.py` only calls `get_mn_max` and `get_x{1,2}_n_modes`). The shim may implement them cheaply.

**Basis evaluation** (`_evaluate.py`). Selector strings are `CHARACTER(LEN=2)`.

| Routine | Call site | Args (dtype/shape) | Returns | Notes |
|---|---|---|---|---|
| `evaluate_base_tens(s, theta, zeta, var, sel_deriv_s, sel_deriv_f, result)` | `:89` | `float64(ns)`, `(nt)`, `(nz)`, str2, str2, str2, `result float64(ns,nt,nz)` F-order | filled in place | Python passes `""` / `"r"` / `"rr"` for `sel_deriv_s` (see Open question Q1). |
| `evaluate_base_list_tz(n_s, n_tz, s, thetazeta, var, sel_s, sel_f, result)` | `:121` | ints, `float64(n_s)`, `float64(2,n_tz)`, str2 ×3, `result(n_s,n_tz)` | in place | same selectors |
| `evaluate_base_list_tz_all(n_s, n_tz, s, thetazeta, Qsel, *10 outputs)` | `:148` | outputs `(n_s,n_tz)` ×10 in the order `Q, dQ_ds, dQ_dthet, dQ_dzeta, dQ_dss, dQ_dst, dQ_dsz, dQ_dtt, dQ_dtz, dQ_dzz` | in place | |
| `evaluate_base_list_stz_all(n, s, thetazeta, Qsel, *10 outputs)` | `:176` | `s(n)`, `thetazeta(2,n)`, outputs `(n)` ×10, same order | in place | a point list, not a tensor product |
| `evaluate_base_tens_all(n_s, n_t, n_z, s, theta, zeta, Qsel, *10 outputs)` | `:203` | outputs `(n_s,n_t,n_z)` ×10 | in place | |
| `evaluate_hmap(n, X1, X2, zeta, dX1_ds, dX2_ds, dX1_dt, dX2_dt, dX1_dz, dX2_dz, coord, e_s, e_t, e_z)` | `:210` | 9 inputs `float64(n)`, 4 outputs `float64(3,n)` F-order | in place | uses `hmap_new_auxvar(hmap, zeta, xv, .F.)` |
| `evaluate_hmap_only(n, X1, X2, zeta, pos, dx_dq1, dx_dq2, dx_dq3)` | `:222` | 3 inputs, 4 outputs `(3,n)` | in place | |
| `evaluate_hmap_derivs(n, X1, X2, zeta, k_11, k_12, k_13, k_22, k_23, k_33)` | `:226` | 3 inputs, 6 outputs `(3,n)` | in place | `get_ddx_dqij_aux`, needs the 2nd-derivative auxvar |
| `evaluate_metric_derivs(n, X1, X2, zeta, 18 reference-derivative inputs, 18 dg outputs)` | `:230` | Python input order: `dX1_dr, dX2_dr, dX1_dt, dX2_dt, dX1_dz, dX2_dz, dX1_drr, dX2_drr, dX1_drt, dX2_drt, dX1_drz, dX2_drz, dX1_dtt, dX2_dtt, dX1_dtz, dX2_dtz, dX1_dzz, dX2_dzz`; outputs `float64(n)` ×18 in the order `dg_{ss,st,sz,tt,tz,zz}_d{s,t,z}` | in place | Fortran formal-arg order matches the Python order (checked). |
| `evaluate_jac_h_derivs(n, X1, X2, zeta, dX1_ds, dX2_ds, dX1_dt, dX2_dt, dX1_dz, dX2_dz, dJh_ds, dJh_dt, dJh_dz)` | `:241` | 9 inputs, 3 outputs `(n)` | in place | |
| `evaluate_profile(n_s, s, deriv, var, result)` | `:295` | int, `float64(n)`, int, str (`iota`, `p`, `chi`, `Phi`), `result(n)` | in place | Aborts with `TypeInfo=InitializationError` if the profile is not allocated. Derivative is w.r.t. rho. |
| `evaluate_rho2_profile(n_s, rho2, deriv, var, result)` | `:336` | same | in place | Derivative is w.r.t. `rho2 = s`. No allocation check (undefined if unallocated). |

Not called by Python in scope (listed for completeness): `evaluate_hmap_pw`, `evaluate_hmap_only_pw`, `evaluate_jac_h_derivs_pw` (point-wise variants), `init_boozer`, `get_boozer`, `find_pest_angles_2D`, `evaluate_boozer_list_tz_all`. These belong to the Boozer/SFL agent.

---

## 2. Per Fortran routine in `state.F90`

State kept in the module (`MODgvec_py_state`): `functional` (`CLASS(t_functional_mhd3d), ALLOCATABLE`), `initialized`, `nfp`. All other state lives in the `MHD3D_Vars`, `Output_Vars`, `Analyze`, `Restart`, `ReadInTools` modules (process-global). Solution dofs: `functional%minimizer%vars%dofs(0)%{X1,X2,LA}`, each a 2D array `(s-nbase, modes)`.

| Routine | Computes / does | Modules called | State touched |
|---|---|---|---|
| `Init(parameterfile)` | `reset_subregion`, enter `startup`, `par_Init` (MPI/serial; abort if MPI with >1 rank), banner, exit `startup`. `FillStrings(parameterfile)` loads the key/value table. Enter `initialize`: `InitOutput`, `InitAnalyze`, allocate `functional`, `functional%init()` (builds bases, grids, hmap, profiles). `IgnoredStrings()` prints the unused keys. Sets `nfp`, `initialized`. | Globals, MPI, ReadInTools, Output, Analyze, MHD3D | `functional`, `nfp`, `initialized`, all MHD3D_Vars |
| `InitSolution(RestartFile_in, do_WriteState_in)` | wraps `functional%InitSolution` in subregion `initialize solution` | MHD3D (InitSolution) | `dofs(0)`, profiles |
| `ReadState(statefile)` | `RestartFromState(statefile, dofs(0))`, then `outputLevel = outputLevel_r` | Restart, ReadState_Vars | `dofs(0)`, `outputLevel` |
| `minimize` | timer, `functional%minimize(dt_in, logfinaliter, maxIter_in, minimize_tol)`, `CLOSE(logUnit)`, timing message, flush. Prints `msec/iteration` using `MaxIter` (division by 0 if `MaxIter` is 0). | MHD3D | minimizer vars |
| `set_Bext_squared` | assigns the `Bext_squared` global | MHD3D_Vars | `Bext_squared` |
| `update_boundary` | calls `functional%update_boundary(dt, reset_minimizer, blend_depth_in=blend_depth)`. The result `dt_out` is left unset. | MHD3D | `dofs`, `free_b_minimizer` |
| `get_iterations`, `get_dt`, `set_dt` | trivial accessors on `minimizer%vars`, guarded by `ALLOCATED(minimizer)` | none | none |
| `get_free_boundary_[max_]dt`, `set_...` | accessors on `free_b_minimizer`. Abort if unallocated. | MHD3D_Vars | `free_b_minimizer` |
| `reset_descent` | `minimizer%reset()` | none | minimizer |
| `get_minimize_tol`, `get_outputlevel`, `get_spectral_width`, `get_gnorm`, `get_xnorm` | read globals | MHD3D_Vars, Output_Vars | none |
| `get_X1_n_modes`, `get_X2_n_modes` | `X?_base%f%modes` | MHD3D_Vars | none |
| `get_boundary_forces` | packs `Xmn` (m,n) and the forces of X1 then X2 into the caller's arrays. `m=-1`, `n=0`, `forces=0` before filling. | MHD3D_Vars | caller arrays |
| `save_statefile` | `Analyze` + `WriteState` for the current iteration | Analyze, Restart | output files |
| `get_iota`, `set_iota` | profile copy out and in. `set_iota` rebuilds `chi_profile` and `chiPrime_GP`. | rProfile_base, MHD3D_evalFunc | `iota_profile`, `chi_profile`, `chiPrime_GP` |
| `reset_LA` | zero or reinit lambda dofs | MHD3D (`Init_LA_from_Solution`) | `dofs(0)%LA` |
| `get_angle_integration_points`, `get_integration_points[_num]`, `get_sgrid_*`, `get_modes`, `get_mn_max`, `get_mn_IP`, `get_s_nBase`, `get_s_IP` | copy the grid and basis metadata | base, sgrid | none |
| `select_base[_dofs]`, `evaluate_base_select` | map `'X1'|'X2'|'LA'` to (base, dofs) pointers. Map selector strings to the integer derivative codes. Unknown `var` aborts. | MHD3D_vars | none |
| `evaluate_base_*` | OpenMP loop over `s`: `base%s%evalDOF2D_s(s_i, modes, deriv_s, dofs)` gives the Fourier dofs at s. Then `base%f%evalDOF_xn` (point list), `evalDOF_xn_tens` (tensor) or `evalDOF_x` (single point) evaluate the Fourier series with `deriv_f`. The `*_all` variants compute dofs for deriv `0`, `DERIV_S`, `DERIV_S_S` and the Fourier derivatives `T`, `Z`, `TT`, `TZ`, `ZZ` from them. | base, sbase, fbase | none (read-only) |
| `evaluate_hmap`, `_only`, `_derivs`, `evaluate_metric_derivs`, `evaluate_jac_h_derivs` | pointwise maps through `hmap`. The non-`_pw` variants build per-zeta auxiliary vars with `hmap_new_auxvar(hmap, zeta, xv, need_2nd)`. The `X1`, `X2` derivatives enter through the chain rule: `e_s = dX1_ds*dx_dq1 + dX2_ds*dx_dq2`, `e_zeta = ... + dx_dq3`. The metric derivatives are assembled from `eval_gij_aux` and `eval_gij_dq_aux` with the tangent vectors `(dX1,dX2,0|1)`. | hmap | none |
| `evaluate_profile`, `evaluate_rho2_profile` | copy profile polymorphically, call `eval_at_rho(s, deriv)` or `eval_at_rho2(rho2, deriv)` in a serial loop | rProfile | none |
| `Finalize` | `functional%free()`, deallocate, `FinalizeAnalyze/Output/Restart/ReadIn`, `par_Finalize`, `initialized=F`, footer, flush | many | everything |

`run.F90` (`MODgvec_py_run`): `start_rungvec` (reset subregion, `par_init`, `rungvec(parameterfile, restartfile_in)`, `par_finalize`) and `cleanup` (frees `rungvec::functional`, same finalizers as `Finalize`, `n_warnings_occured = 0`). State: `initialized` only. `binding.F90` (`MODgvec_py_binding`): `redirect_stdout`, `flush_stdout`, `redirect_abort` (details in section 4).

---

## 3. Wrapper mechanism and what a C shim must emulate

Layers (documented in `lib.py:1-14`): Fortran, then f90wrap-generated Fortran wrappers, then f2py C wrappers, then `_lib.py` (f90wrap Python), then `lib.py`, then `core.state`.

| Aspect | f90wrap/f2py behavior | C shim must |
|---|---|---|
| Module access | `from gvec._lib import modgvec_py_state as _state` is an object. Routines are lowercased callables. Module variables (`initialized`, `nfp`, `maxlen`) are attributes backed by getter/setter. | Provide objects named `_state`, `_binding`, `_run`, `_globals` in `gvec.lib`, with attributes `initialized`, `nfp`, `maxlen` reading the C state live (property or module `__getattr__`). |
| Scalars | `intent(in)` scalars are passed by reference. `intent(out)` scalars and function results are returned. Multiple outs become a tuple (`get_integration_points_num` returns 3-tuple, `get_mn_max` a 2-tuple, `get_integration_points` returns `(t_w, z_w)`). | Return the same tuples. Single values are returned bare. |
| Optional args | `None` or an omitted keyword means "absent". `minimize` passes `None` for each. `update_boundary(..., blend_depth=)` is a keyword. `initsolution(do_writestate_in=False)` and `initsolution(path, False)` both occur. | Accept `None` as absent. Keep the lowercase keyword names `do_writestate_in`, `restartfile_in`, `blend_depth`. |
| Arrays | f2py copies a non-contiguous or wrong-dtype argument into a Fortran-contiguous temporary for `intent(in)`. For `intent(out)`/`inout` arrays it requires an F-contiguous float64/int32 array of the right shape, else it raises. Output arrays are written in place. | Accept buffer-protocol arrays. Require F-contiguity for outputs (all `np.zeros(..., order="F")` in Python are). Write in place. Check dtype/shape and raise `ValueError`/`TypeError` with a clear message. |
| Dimensions | Assumed-shape `result(:,:,:)` takes its shape from the argument. Explicit-shape `s(n_s)` and `result(n_s,n_tz)` take sizes from the integer arguments. | The C API takes explicit sizes. The shim passes `arr.shape`. Validate that the integer arguments equal the array shapes (f2py raises on a mismatch). |
| Strings | `CHARACTER(LEN=2)` is blank padded or truncated to 2 chars. `CHARACTER(255)` truncates a long path silently. Assumed-length strings are passed as-is. A `Path` object is converted via `str()`. | Emulate: take `str(x)`, pad or truncate to the declared length for selectors and `RestartFile_in`/`statefile`, strip trailing blanks. Define a policy for paths over 255 chars (raise instead of truncating silently; see Q6). |
| Derived types | `t_rProfile_bspl(knots, coefs)` etc. are Python wrappers around an opaque handle (a pointer-sized int array). `set_iota` receives that handle. Fortran side `iota_profile = iota_fobj` makes a deep copy. | Provide `c_rProfile`, `t_rProfile_poly(coef)`, `t_rProfile_bspl(knots, coefs)` Python classes holding a C handle with a destructor. `set_iota` copies, so the caller may free its object afterwards (`del fobj`, `minimize.py:213`). Constructors belong to the rProfile port (other doc). |
| Errors | `abort` calls `f90wrap_abort(msg)`, which raises `RuntimeError(msg)` in Python. Message format: `"<region(s)> | <ErrorType> | <text>[,IntInfo=..][,RealInfo=..]"` (`globals.F90:240-262`). `errors.catch_gvec_errors` regex-parses this. | See section 4. |
| Threading | Wrappers run with the GIL held. Fortran uses OpenMP internally in the `evaluate_*` loops. | Same: the C library may use OpenMP. Optionally release the GIL for long calls (`minimize`, `evaluate_*`). The C library is not thread-safe because of globals (section 5). |
| Case | f90wrap lowercases names (`get_x1_n_modes`, `get_fnorm_boundary`, `set_bext_squared`). The Fortran source uses mixed case. | Expose lowercase names only (optionally add aliases). |

Unsupported in the port unless needed: `get_iota()` returning a polymorphic profile (the Python caller is dead code).

---

## 4. stdout redirection and abort handling

**stdout.** `Unit_stdOut` is `OUTPUT_UNIT` (6) (`globals.F90:56`). All `SWRITE(Unit_stdOut, ...)` write there.

| Step | Fortran | C equivalent |
|---|---|---|
| `bind` with `redirect_stdout=True` | `redirect_stdout(file)` closes unit 6, reopens it on `file` with `POSITION='APPEND'`, `FORM='FORMATTED'`. The file is a `NamedTemporaryFile` (`gvec-stdout-*`), a user `Path` (created with `touch`), or a file-like with `.name`. | Global `FILE *gvec_out`. `gvec_redirect_stdout(path)` does `fclose` (if not the process stdout), then `fopen(path, "a")`. Abort on failure (`could not open file '...' for stdout redirect.`). |
| Reading output | `State.stdout` calls `flush_stdout()` if bound, then Python reads the file from offset 0 (`_class.py:121-126`). | `gvec_flush_stdout()` does `fflush(gvec_out)`. Failure aborts. |
| Not redirected | Output goes to the process stdout (fd 1). | `gvec_out = stdout`. Python's own `sys.stdout` buffering can interleave. Flush before returning to Python. |
| After `unbind` | Fortran does not restore unit 6. The next `bind` calls `redirect_stdout` again (CLOSE then OPEN). If the file is gone, the OPEN may fail. | Mirror this. `fclose` is only safe once, so guard against a double close and against closing `stdout`. |
| Abort text | `Abort` also `WRITE`s a banner to `Unit_stdOut` and flushes before raising. | Write the same banner to `gvec_out`. |

**Abort.** `redirect_abort()` sets the function pointer `RaiseExceptionPtr` and `print_backtrace = .FALSE.`. `Abort` builds `errmsg = "<active_region joined by .> | <TypeInfo or RuntimeError> | <message>[,IntInfo=<I8>][,RealInfo=<F24.19>]"`, calls `reset_subregion()`, prints the banner, then `RaiseExceptionPtr(errmsg)`. If no pointer is set it executes `ERROR STOP 2` (process dies). The f90wrap raise does not return to the Fortran caller, so the rest of the Fortran call stack is skipped without cleanup. This is why `with_binding` always calls `unbind(cleanup=True)` after an exception.

Error types handled by Python (`errors.py:ERROR_MAP`): `RuntimeError`, `MissingParameterError`, `InvalidParameterError`, `FileNotFoundError`, `InitializationError`. Any other type string is not in `ERROR_PATTERN`, so the `RuntimeError` propagates unconverted. The `UnknownError` branch is unreachable (pattern only matches keys of `ERROR_MAP`).

C port:
- `gvec_abort(file, line, errtype, fmt, ...)` formats the same message string, then either calls a registered handler (`gvec_set_abort_handler`) or `abort()`/`exit(2)`.
- The handler does `longjmp` to a `setjmp` established at each public API entry (`GVEC_API_ENTER()` macro), so deep C frames unwind in constant time as in f90wrap. The shim then raises `RuntimeError(msg)`. Alternative: error codes plus `gvec_last_error()` and checking return values everywhere. That is cleaner but needs every internal call site to propagate. Recommendation: `setjmp/longjmp` at the API boundary (matches Fortran semantics), plus a documented rule that after an abort the state is invalid and `finalize()` must be callable on a partially initialized state without crashing.
- The message must be reproduced byte-for-byte in the `region | Type | text` part. Tests assert on it (section 7).
- Subregion stack: `enter_subregion` / `exit_subregion` (max depth 5, abort if depth exceeded or the exited name differs from the active one), reset on abort and at `Init`.

---

## 5. Lifecycle and global state

State machine (`_binding.py`):

| Event | Python | Fortran effect |
|---|---|---|
| `State(...)` | reads the parameter file, checks line length against `MAXLEN` | none (lazy) |
| first method with `@with_binding` | `bind(force=True)` | `_run.cleanup()` if `_run.initialized`. `_binding.redirect_abort()`. `redirect_stdout`. `chdir(rundir)`. `_state.init(name)`, then `initsolution` or `readstate`. Checks `_state.initialized`. |
| another `State` used | `bound_state.unbind()` then bind | `_state.finalize()` then `init` again (full rebuild, statefile reread; in-memory minimization progress is lost unless saved) |
| exception in a bound method | `unbind(cleanup=True)`, re-raise | `finalize()` even if `initialized` is false |
| `State.__del__` | `unbind()` if bound | `finalize()`; also closes `_stdout` (the NamedTemporaryFile is deleted) |

Global facts the port must keep:
- **One live state per process.** `bound_state` (a Python module global) tracks which `State` owns the library. The Fortran side holds `functional` and the `MHD3D_Vars`/`Output_Vars`/`Restart`/`Analyze`/`ReadInTools` globals. There is no handle argument anywhere. Multi-process (multiprocessing) works because each process has its own library image. Threads in the same process cannot hold two states.
- `Init` is not idempotent. `_state.initialized` set means the Python side raises ("Fortran library is initialized, but no state is bound!?"). `bind` therefore requires a clean `finalize`.
- `_run.initialized` and `_state.initialized` are separate flags. Both finalizers share the same sub-system finalizers, so after `_run.cleanup()` the library is clean.
- Working directory matters: `init` is called with the parameter file name relative to `rundir`, output files and `logUnit` are written to cwd, and `chdir(rundir)` wraps `minimize`. Relative `statefile` paths are re-based on `rundir` (`_binding.py:119-123`). Absolute path is passed for `initsolution` (line 117).
- `nfp` is cached in `_state.nfp` at `Init`.
- `n_warnings_occured` is reset only by `_run.cleanup`, not by `Finalize`.
- Boozer objects and profile handles (`_children`) are Python-owned. They are dropped before `finalize` (only `del child` of a loop variable, which does not free anything by itself; the C shim must free through the handle destructors, see Q7).
- OpenMP: threads are the process default, and `evaluate_*` loops are `SCHEDULE(STATIC)`. The thread count comes from `OMP_NUM_THREADS`.

Port decision: keep the single-global-instance model for the first parity milestone (it reproduces the Python protocol exactly). Internally put all globals in one `gvec_ctx_t` struct, accessed through `gvec_ctx()` so that a later multi-instance API is possible without rewrites.

---

## 6. Suggested C API and Python shim design

### 6.1 C library (header `gvec_state.h`)

All functions return `int` (0 = ok, nonzero = error with the message from `gvec_last_error()`) unless noted. Arrays are column-major `double*` / `int32_t*`, as in the Fortran, so that results are byte-compatible.

```c
/* lifecycle */
int  gvec_py_init(const char *parameterfile);
int  gvec_py_initsolution(const char *restartfile /*NULL=absent*/, const int *do_writestate /*NULL=absent*/);
int  gvec_py_readstate(const char *statefile);
int  gvec_py_finalize(void);
int  gvec_py_save_statefile(void);
int  gvec_py_is_initialized(void);  int gvec_py_nfp(void);
/* binding/run */
int  gvec_redirect_abort(void);     int gvec_redirect_stdout(const char *file);
int  gvec_flush_stdout(void);       int gvec_run_cleanup(void);  int gvec_run_is_initialized(void);
int  gvec_maxlen(void);
/* minimizer */
int  gvec_minimize(const double *dt, const int *logfinaliter, const int *maxiter, const double *tol);
int  gvec_update_boundary(double dt, int reset_minimizer, const double *blend_depth, double *dt_out);
int  gvec_set_bext_squared(const double *b2, int n);
int  gvec_get_boundary_forces(int32_t *m, int32_t *n, double *forces, int len);
int  gvec_get_fnorm_boundary(double out[6]);
int  gvec_get_{gnorm,xnorm,minimize_tol,spectral_width,dt,free_boundary_dt,free_boundary_max_dt}(double *out);
int  gvec_set_{dt,free_boundary_dt,free_boundary_max_dt}(double dt);
int  gvec_get_iterations(int *out);  int gvec_get_outputlevel(int *out);
int  gvec_reset_descent(void);       int gvec_reset_la(void);
int  gvec_set_iota(const gvec_rprofile_t *p);   /* deep copy, as in Fortran */
/* grids */
int  gvec_get_integration_points_num(const char var[2], int *ns, int *nt, int *nz);
int  gvec_get_integration_points(const char var[2], double *s_gp, double *s_w, double *t_w, double *z_w);
int  gvec_get_sgrid_nelems(int*);  int gvec_get_sgrid_positions(double *sp /*nelems+1*/);
int  gvec_get_mn_max(const char var[2], int *m, int *n);
int  gvec_get_angle_integration_points(double *theta, int nt, double *zeta, int nz);
int  gvec_get_x1_n_modes(int*);    int gvec_get_x2_n_modes(int*);
/* evaluation (naming mirrors the Fortran) */
int  gvec_evaluate_base_tens(...);          int gvec_evaluate_base_list_tz(...);
int  gvec_evaluate_base_list_tz_all(...);   int gvec_evaluate_base_list_stz_all(...);
int  gvec_evaluate_base_tens_all(...);
int  gvec_evaluate_hmap(...);  gvec_evaluate_hmap_only(...);  gvec_evaluate_hmap_derivs(...);
int  gvec_evaluate_metric_derivs(...);  gvec_evaluate_jac_h_derivs(...);
int  gvec_evaluate_profile(int n,const double*s,int deriv,const char*var,double*out);
int  gvec_evaluate_rho2_profile(...);
```

Rules:
- Implementation keeps the same internal split as Fortran: `select_base_dofs`, `evaluate_base_select` helpers, then simple loops (OpenMP `parallel for schedule(static)` with per-thread scratch dofs).
- `NULL` for optional scalars (`const double *`) replaces Fortran `OPTIONAL`.
- Evaluation outputs are caller-allocated. No allocation in the API, no ownership transfer.
- Selector strings: use a 2-char array without NUL (matching `CHARACTER(LEN=2)`) or a `const char*` normalized internally (strip, compare). The shim passes the Python string unchanged.
- Strings in errors: `gvec_last_error()` returns the full `region | Type | msg` string.

### 6.2 Python shim (package `gvec_c_shim`, installed as `gvec.lib` replacement; `gvec._lib` is not needed)

| Piece | Design |
|---|---|
| Extension | `_gvec_c` compiled C-extension (CPython API or cffi/nanobind). Nanobind or cffi both give buffer-protocol access to NumPy arrays without copies. |
| Modules | `gvec.lib` exposes `_binding`, `_run`, `_state`, `_globals` as `types.SimpleNamespace`-like objects (or small classes with properties for `initialized`, `nfp`, `maxlen`). `lib.py` keeps the other names (`t_sfl_boozer`, `c_rProfile`, `t_rProfile_poly`, `t_rProfile_bspl`, `t_fBase`, `MAXLEN`) provided by the other shims. |
| Calling convention | Same as f90wrap: lowercase names, positional arguments identical to the Fortran order, `None` = absent, outputs returned as tuples where Fortran has `intent(out)` scalars, arrays filled in place. |
| Array checks | `PyObject_GetBuffer` with `PyBUF_F_CONTIGUOUS|PyBUF_WRITABLE` for outputs, `float64` or `int32` and shape checked against the integer arguments. For inputs, convert with `numpy.asfortranarray(dtype=float64)` inside the shim, as f2py does implicitly. |
| Strings | `str(arg)` (accept `Path`), encode UTF-8. Emulate padding/truncation (section 3). |
| Errors | If the C function returns nonzero, raise `RuntimeError(gvec_last_error())`. `errors.catch_gvec_errors` stays unchanged and converts it. For a missing separator format, still raise `RuntimeError`. |
| GIL | Release around `minimize`, `evaluate_*`. The C globals are not thread-safe, so a module-level `threading.Lock` guards all calls. |
| Profiles | `t_rProfile_poly(coefs)` and `t_rProfile_bspl(knots, coefs)` return a Python object owning a `gvec_rprofile_t*`. `__del__` frees it. `set_iota` deep-copies. |
| Test hooks | `_state` exposes the same `initialized` / `nfp` attributes as live reads. |

No change to `core/state/*.py` is needed if the shim reproduces section 1.

---

## 7. Test plan per `_state` function

Reference runs use the Fortran build (`tools/run_ref.sh`), compared with the C build using `tools/compare.py`. Tolerances: exact (bitwise) for integer/metadata functions and string messages, rel `1e-12` abs `1e-14` for pure evaluations on identical dofs, looser (`1e-8`) after a minimization because of reduction order. Cases: a fixed-boundary tokamak/stellarator (e.g. W7X-like), a case with `hmap=knot` or `frenet`, a free-boundary case with `Bext_squared`.

| Function | Test | Pass criterion |
|---|---|---|
| `init`, `initsolution`, `readstate`, `finalize`, `initialized` | init from the parameter file, assert `initialized`, `nfp`. Init, finalize, init again (twice in a row). Init with a state file, and with `initsolution(statefile, False)`. Init after a failed init. | Same flags and `nfp`. Second init yields identical dofs. No leaks (valgrind/ASan). |
| abort handling | missing parameter, bad value, file not found (`FileNotFoundError`), a negative Jacobian (`InitializationError`), unknown `var`, `set_dt` before init. | Message string identical to the Fortran reference (`region | Type | msg`). Python exception class equals the Fortran's. Library recoverable after `finalize`. |
| `redirect_stdout`, `flush_stdout` | redirect to a temp file, init, read through `State.stdout`. Redirect to an unwritable path. | Content matches the reference except timestamps and timings (mask them). Failure produces the same abort text. |
| `minimize`, `get_iterations`, `get_dt`, `set_dt`, `reset_descent`, `get_minimize_tol` | 10 iterations from the same start. Compare the iteration count, `dt`, dofs (`evaluate_base_tens` of X1/X2/LA), force norms. Test `None` for each optional. `maxIter=0`. | Bitwise for 1 iteration, `1e-8` rel afterwards. `maxIter=0` should not divide by zero (the Fortran prints inf/NaN in the timing line, so mask it). |
| `save_statefile` | write a state, read back with `readstate`, compare dofs and the file format against the Fortran state file (netCDF or other, see `design_io_formats.md`). | Round trip exact. |
| `set_iota`, `reset_LA`, `get_iota` | set a polynomial and a B-spline iota, then `evaluate_profile("iota")` and `"chi"` (including derivative 1). Compare `chiPrime_GP` via a force evaluation. `reset_LA` with `init_LA` true and false. | `chi = Phi_edge ∫ iota`. Matches the reference. `get_iota` not implemented (Python path is dead). |
| `set_bext_squared`, `update_boundary`, `get_boundary_forces`, `get_Fnorm_boundary`, `get_gnorm`, `get_xnorm`, `get_spectral_width`, `get/set_free_boundary_[max_]dt` | one free-boundary update with a fixed `B_ext²`. `dt_out` must be ignored. Check `m,n` ordering (X1 then X2, `m=-1` filler never survives for `M` correct). Wrong size `Bext_squared`. Accessors before the minimizer is allocated (abort messages). | Forces `1e-10` rel. Messages identical. |
| `get_integration_points_num`, `get_integration_points`, `get_sgrid_*`, `get_mn_max`, `get_angle_integration_points`, `get_x1/x2_n_modes` | all three `var`, plus an invalid `var`. | Bitwise equal. |
| `evaluate_base_tens`, `_list_tz` | `X1`, `X2`, `LA`, every selector combination in {`""`,`"s"`,`"ss"`} x {`""`,`t`,`tt`,`z`,`zz`,`tz`}. Check the radial derivative with both `"s"`/`"ss"` and the strings `core` sends (`"r"`/`"rr"`, see Q1). Single point, `rho` at 0 and 1. | rel `1e-12`. Finite-difference sanity check of derivatives. |
| `evaluate_base_*_all` | compare each of the 10 outputs against the corresponding `evaluate_base_*` call and against the reference. Tensor vs list agreement. | rel `1e-12` |
| `evaluate_hmap[_only|_derivs]`, `evaluate_metric_derivs`, `evaluate_jac_h_derivs` | random points per hmap type. Compare with finite differences of `evaluate_hmap_only` and with the reference. `n=1`, `n=0`. | rel `1e-11` (FD `1e-6`) |
| `evaluate_profile`, `evaluate_rho2_profile` | the four profile names, derivatives 0..4, rho in [0,1]. Unallocated profile aborts with `InitializationError`. Invalid name aborts. | rel `1e-13`. Messages identical. |
| `_run.cleanup`, `_run.initialized` | call after a Python-side init. Call with nothing initialized. | no crash, `n_warnings_occured = 0` |
| Python-level | run `pytest` from `python/tests` (upstream) against the shim. Test `with_binding` switching between two `State` objects, stdout capture, `__del__`. Run the upstream `core.run` examples. | All upstream tests pass unchanged. |

---

## 8. Open questions

| # | Question | Evidence | Proposed handling |
|---|---|---|---|
| Q1 | **Radial derivative selector mismatch.** `_evaluate.py:55,115` passes `""|"r"|"rr"` as `sel_deriv_s`, but `evaluate_base_select` only maps `'s'` and `'ss'` and defaults everything else to 0. | `state.F90` `evaluate_base_select`, `_evaluate.py` regex `(r{0,2})(...)` | Check the upstream tests. If `evaluate_base_tens(..., derivs="r")` returns the undifferentiated field, it is an upstream bug. The port should be bit-compatible first (reproduce), then report upstream. Needs a decision whether to fix. |
| Q2 | `REAL` vs `REAL(wp)` in `state.F90` (bare `REAL` for dummy arguments). | Build flags not visible in the scoped files | Confirm `-fdefault-real-8` in the upstream CMake. If not, f2py copies would convert types silently. The C port uses `double` everywhere. |
| Q3 | `update_boundary` returns `dt_out` uninitialized. | `state.F90` function body | Return nothing meaningful (Python ignores it). In C, set `*dt_out = dt` or leave unset (document). |
| Q4 | `minimize` timing message divides by `MaxIter`, which can be 0 with `maxIter_in=0`. | `state.F90` `minimize` | Guard for 0 in C (the Fortran output would show Inf/NaN). Decide whether tests mask this line. |
| Q5 | Exact f90wrap behavior on abort: the abort callback is a generated C function (`f90wrap_abort`, not in the pinned `src/`). Whether it uses `longjmp`, and whether the Fortran stack is unwound, cannot be confirmed from the scoped files. | `binding.F90` interface block only | Assume skip-without-cleanup (consistent with `unbind(cleanup=True)`). Verify against the build artifacts (`_lib.py` is generated and large). |
| Q6 | Path length: `CHARACTER(255)` for `RestartFile_in` and `statefile` truncates silently, while `parameterfile` is assumed-length. | `state.F90` `InitSolution`, `ReadState` | Raise on >255 chars in the shim, or use longer buffers. Decide whether to preserve truncation. |
| Q7 | `unbind` does `del child` for items in `_children`. This only deletes the loop variable, so the objects are not freed there, and Fortran-side handles may outlive `finalize`. | `_binding.py:154-157` | The shim's handle destructors must tolerate use after `finalize` (or set a generation counter and raise). |
| Q8 | `gvec_flush_stdout` is called on a closed/unredirected unit if `_class.stdout` is read while bound but `redirect_stdout=False`. The property returns `""` before that, so it is not reachable. | `_class.py:119-123` | none |
| Q9 | Several dead or unused Fortran entry points (`get_iota`, `evaluate_hmap_pw`, `evaluate_hmap_only_pw`, `evaluate_jac_h_derivs_pw`, `get_modes`, `get_mn_IP`, `get_s_nBase`, `get_s_IP`, `start_rungvec`). | grep over `python/gvec` | Implement the cheap ones for parity, skip `get_iota`. Confirm with the user. |
| Q10 | MPI: `Init` aborts if compiled with MPI and `nRanks>1`. | `state.F90` | The C port is serial + OpenMP only. Document `comm_in` is unsupported. |
| Q11 | The `Init` failure path leaves `functional` allocated with `initialized=F`. Python then calls `finalize()` which must be safe on a partially built object. | `_binding.py:128-132` | C `finalize` must free every sub-object only if allocated (NULL-safe). |
| Q12 | Interface order between `evaluate_metric_derivs` Python names (`dX1_dr`) and Fortran names (`dX1_ds`) is by position only. | `_evaluate.py:233-238` | Verified positional match. A test in section 7 pins it. |
