# Design: `InitMHD3D` (src/functionals/mhd3d/mhd3d.F90)

Source: `upstream/src/functionals/mhd3d/mhd3d.F90`, `InitMHD3D` = lines 50-497. Callees in the same file: `InitFreeBoundary` (500-599), `InitProfile` (600-705), `get_iMode` (826-845).
Line numbers inside the routine were counted by hand from a read of the file and may be off by ±2. Constants come from `src/defines.FPP`, module variables from `mhd3d_vars.F90`.
`MPIroot` = rank 0. In a serial C port treat `MPIroot` as always true and drop `par_BCast`/`par_barrier`.

## 1. Step order

| # | Step | Lines | Routines called |
|---|------|-------|-----------------|
| 0 | `enter_subregion("init-MHD3D")`, `par_Barrier` | 94-95 | |
| 1 | Reset proposals on every call: `proposal_mn_max=(2,0)`, X1 `"_cos_"`, X2 `"_sin_"`, LA `"_sin_"` | 99-102 | |
| 2 | Read `whichInitEquilibrium`; if 1 call `InitVMEC` | 104-105 | `GETINT`, `InitVMEC` |
| 3 | Minimizer params | 107-119 | GET* |
| 4 | `FreeBoundary`, `fac_nyq` | 121, 123 | GET* |
| 5 | Constants `mu_0=2e-7*2pi`, `gamm=0`, `sgammM1=1/(gamm-1)=-1` | 126-128 | |
| 6 | `init_LA` | 130 | GETLOGICAL |
| 7 | `SELECT which_init` (see below) | 132-187 | `hmap_new`, `InitProfile` x2 (case 0), `InitProfile` (case 1, optional) |
| 8 | (MPIroot) `Phi_profile`, `chi_profile` | 189-194 | `t_rProfile_poly`, `%antiderivative()` |
| 9 | `getBoundaryFromFile`; case 1: filename, scale, `boundaryFromFile_new`, override `nfp_loc`, proposals | 196-214 | `boundaryFromFile_new` |
| 10 | Broadcast proposals and `nfp_loc` (no-op in serial) | 215-219 | `par_BCast` |
| 11 | enter "discretization": read X1X2/LA deg, continuity, mn_max, sin_cos | 221-233 | GET* |
| 12 | `mn_nyq` from `fac_nyq` and `hmap%n_max` (or read, if `fac_nyq==-1`) | 235-249 | `GETINTARRAY` |
| 13 | `grid_type`, `degGP` | 255-256 | GETINT |
| 14 | Build `sgrid` (uniform/sqrt_s from `nElems`; custom from `sgrid_rho`) | 258-267 | `sgrid%init` |
| 15 | Build `X1_base`, `X2_base`, `LA_base` | 269-272 | `base_new` |
| 16 | `hmap_auxvar` | 274 | `hmap_new_auxvar` |
| 17 | VMEC consistency warnings (only warnings, no abort) | 276-297 | |
| 18 | `nDOF_X1/X2/LA` | 299-301 | |
| 19 | X1/X2 axis-BC reads, then `X1_BC_type`, `X2_BC_type` | 304-348 | GETINT x5 |
| 20 | LA axis-BC reads, then `LA_BC_type` | 350-366 | GETINT x5 |
| 21 | exit "discretization"; enter "boundary" | 368-369 | |
| 22 | (MPIroot) `init_average_axis`, allocate and zero `X1_b,X2_b,LA_b,X1_a,X2_a` | 371-386 | |
| 23 | (MPIroot) axis modes `X1_a`, `X2_a` if `init_BC in {0,2}` | 389-408 | `get_iMode` |
| 24 | (MPIroot) edge modes `X1_b`, `X2_b`: from parameter file if `getBoundaryFromFile==-1 && init_BC in {1,2}`; else `BFF%convert_to_modes` | 409-432 | `get_iMode` / `convert_to_modes` |
| 25 | `boundary_perturb`; allocate `X1pert_b,X2pert_b` if `boundary_perturb OR FreeBoundary` | 435-439 | |
| 26 | If `FreeBoundary`: `InitFreeBoundary` | 441-443 | see section 2.4 |
| 27 | `boundary_perturb_type` string -> int; `boundary_perturb_depth` | 445-458 | abort if invalid |
| 28 | If `boundary_perturb`: read `X1pert_b`, `X2pert_b` | 460-482 | `get_iMode` |
| 29 | exit "boundary"; build minimizer | 483-492 | `new_minimizer` |
| 30 | `InitializeMHD3D_EvalFunc()` | 493 | |
| 31 | exit, `par_barrier` | 494-497 | |

Note the order dependencies: `hmap` must exist before `mn_nyq` (uses `hmap%n_max`) and before `nfp_loc` (case 0). `nfp_loc` and the proposals are final only after step 9. BC tables need the bases (step 15). Boundary reads need `Xmn`, `sin_range`, `cos_range` of the bases.
The parameter-file read order matters only for logging and for the "unused parameter" checks, not for values. A C port can read in any order, but keep this order if the output must show parameters identically.

## 2. Parameters

`GET*` with no `Proposal` is mandatory (abort if absent). "Always" = read on every path. Types: I int, R real, L logical, S string, IA int array, RA real array.

### 2.1 Main body

| Name | Type | Default | Read when | Meaning | Line |
|------|------|---------|-----------|---------|------|
| `whichInitEquilibrium` | I | 0 | always | 0 = parameter file, 1 = VMEC | 104 |
| `MinimizerType` | I | 10 | always | minimizer selection (0 gradient descent, 10 accelerated) | 108 |
| `PrecondType` | I | 1 | always | preconditioner type (-1 off) | 109 |
| `dW_allowed` | R | 1.0e-10 | always | accept step if dW < dW_allowed*W(0) | 111 |
| `maxIter` | I | 5000 | always | max iterations | 112 |
| `outputIter` | I | `maxIter` | always | output interval | 113 |
| `logIter` | I | `maxIter` | always | log interval | 114 |
| `nLogScreen` | I | 1 | always | screen log every n logs | 115 |
| `minimize_tol` | R | 1.0e-12 | always | tolerance | 116 |
| `start_dt` | R | 0.1 | always | initial time step | 117 |
| `doCheckDistance` | L | .FALSE. | always | check distance between logged states | 118 |
| `doCheckAxis` | L | .TRUE. | always | check axis position | 119 |
| `FreeBoundary` | L | .FALSE. | always | enable free boundary | 121 |
| `fac_nyq` | I | 4 | always | Nyquist factor; -1 means read `mn_nyq` | 123 |
| `init_LA` | L | .TRUE. | always | compute lambda from initial map | 130 |
| `which_hmap` | I | 1 | `which_init==0` | hmap type (case 1 hardcodes 1) | 138 |
| `nfp` | I | none (mandatory) | `which_init==0` and `hmap%nfp==-1` | field periods | 143 |
| `PHIEDGE` | R | 1.0 | `which_init==0` | toroidal flux at edge; stored as value/2pi | 146 |
| `init_fromBConly` | L | .FALSE. | `which_init==1` (case 0 sets .TRUE.) | init from BC only | 154 |
| `reinit_BC` | I | -1 | `which_init==1 && init_fromBConly` | -1 keep VMEC axis+boundary, 0 keep boundary/overwrite axis, 1 keep axis/overwrite boundary, 2 overwrite both | 156 |
| `init_with_profile_iota` | L | .FALSE. | `which_init==1` | iota from parameter file instead of VMEC | 162 |
| `init_with_profile_pressure` | L | .FALSE. | `which_init==1` | pressure from parameter file | 168 |
| `getBoundaryFromFile` | I | -1 | always | -1 off, 1 read boundary from netcdf | 196 |
| `boundary_filename` | S(255) | none | `getBoundaryFromFile==1` | boundary file | 201 |
| `scale_minor_radius` | R | 1.0 | `getBoundaryFromFile==1` | scale for boundary | 202 |
| `X1X2_deg` | I | none | always | spline degree X1,X2 | 222 |
| `X1X2_continuity` | I | `X1X2_deg-1` | always | spline continuity | 223 |
| `X1_mn_max` | IA(2) | `proposal_mn_max` | always | (m_max, n_max) of X1 | 224 |
| `X2_mn_max` | IA(2) | `proposal_mn_max` | always | same for X2 | 225 |
| `X1_sin_cos` | S(8) | `proposal_X1_sin_cos` | always | `_sin_`,`_cos_`,`_sincos_` | 226 |
| `X2_sin_cos` | S(8) | `proposal_X2_sin_cos` | always | | 227 |
| `LA_deg` | I | none | always | spline degree of lambda | 230 |
| `LA_continuity` | I | `LA_deg-1` | always | | 231 |
| `LA_mn_max` | IA(2) | `proposal_mn_max` | always | | 232 |
| `LA_sin_cos` | S(8) | `proposal_LA_sin_cos` | always | | 233 |
| `mn_nyq` | IA(2) | none | `fac_nyq==-1` | integration points (theta,zeta); only warns if below minimum | 239 |
| `sgrid_grid_type` | I | 0 | always | -1 custom, 0 uniform, 1 sqrt_s (others: see `sgrid.F90`) | 255 |
| `degGP` | I | `MAX(X1X2_deg,LA_deg)+2` | always | Gauss points per element | 256 |
| `sgrid_nElems` | I | none | `grid_type != -1` | number of elements | 260 |
| `sgrid_rho` | RA alloc | none | `grid_type == -1` | grid points; `nElems=size-1` | 263 |
| `X1X2_BCtype_axis_mn_zero` | I | 0 | always | axis BC for m=n=0 mode (0 = automatic) | 305 |
| `X1X2_BCtype_axis_m_zero` | I | 0 | always | m=0, n!=0 | 306 |
| `X1X2_BCtype_axis_m_odd_first` | I | 0 | always | m=1 | 307 |
| `X1X2_BCtype_axis_m_odd` | I | 0 | always | odd m>1 | 308 |
| `X1X2_BCtype_axis_m_even` | I | 0 | always | even m>0 | 309 |
| `LA_BCtype_axis_{mn_zero,m_zero,m_odd_first,m_odd,m_even}` | I x5 | 0 | always | same 5 for lambda | 351-355 |
| `init_average_axis` | L | .FALSE. | MPIroot | move axis to center of boundary | 372 |
| `average_axis_move_X1` | R | 0.0 | `init_average_axis` | shift of axis in X1 | 374 |
| `average_axis_move_X2` | R | 0.0 | `init_average_axis` | shift in X2 | 375 |
| `X1_a_sin(m;n)`, `X1_a_cos(m;n)`, `X2_a_sin(m;n)`, `X2_a_cos(m;n)` | R | 0.0 (quiet) | `init_BC in {0,2}`, MPIroot | axis Fourier coefficients, see `get_iMode` | 393,396,402,405 |
| `X1_b_sin(m;n)`, `X1_b_cos`, `X2_b_sin`, `X2_b_cos` | R | 0.0 (quiet) | `getBoundaryFromFile==-1 && init_BC in {1,2}`, MPIroot | edge coefficients | 414,417,423,426 |
| `boundary_perturb` | L | .FALSE. | always | perturb boundary | 435 |
| `boundary_perturb_type` | S(8) | `"legacy"` | always | `legacy` -> 0 (BLEND_LEGACY), `cosm` -> 1 (BLEND_COSM), else abort | 445 |
| `boundary_perturb_depth` | R | 0.6 | always | blending depth | 458 |
| `X1pert_b_sin(m;n)`, `X1pert_b_cos`, `X2pert_b_sin`, `X2pert_b_cos` | R | 0.0 (quiet) | `boundary_perturb` | perturbation coefficients | 467,470,476,479 |

`get_iMode` builds the key as `name(m;n/nfp)` with blanks removed (format `"(",I4,";",I4,")"` before blank removal), e.g. `X1_b_cos(2;-1)`. The n index is `Xmn(2,i)/nfp`, so the file uses n in units of field periods. The default 0.0 is quiet (no echo).
Loops: sin modes `sin_range(1)+1:sin_range(2)`, cos modes `cos_range(1)+1:cos_range(2)`, over mode index `iMode`.

### 2.2 `InitProfile(var)` for `var` = `"iota"` and `"pres"` (4-character names)

Called for case 0 always (iota first, then pres, MPIroot), and for case 1 if `init_with_profile_iota` / `init_with_profile_pressure`. Lines 600-705.

| Name | Type | Default | Read when | Meaning |
|------|------|---------|-----------|---------|
| `<var>_scale` | R | 1.0 | always | multiplies coefs (not `vals`... see Q3) |
| `<var>_type` | S(20) | none | always | `polynomial`, `bspline`, `interpolation`, else abort |
| `<var>_coefs` | RA alloc | none | polynomial, bspline | coefficients (a+b s+c s^2... for poly), multiplied by scale |
| `<var>_knots` | RA alloc | none | bspline | first must be 0, last 1 (tol 1e-12), else abort |
| `<var>_vals` | RA alloc | none | interpolation | values |
| `<var>_rho2` | RA alloc | none | interpolation | abscissae, first 0, last 1; size must equal `_vals` |
| `<var>_BC_type_axis` | S(10) | `not_a_knot` | interpolation | matched by `INDEX` against `not_a_knot`,`1st_deriv`,`2nd_deriv` |
| `<var>_BC_type_edge` | S(10) | `not_a_knot` | interpolation | same |
| `<var>_BC_vals` | RA(2) | (0,0) | interpolation and any BC>0 | BC values |

### 2.3 Name check

`var//"_scale"` makes `iota_scale`, `pres_scale`; the other names follow the same rule (`iota_type`, `pres_coefs`, ...).

### 2.4 `InitFreeBoundary` (only if `FreeBoundary`; lines 500-599)

| Name | Type | Default | Read when | Meaning |
|------|------|---------|-----------|---------|
| `free_boundary_minimizer_type` | S | `GD` | always | GD, ADAM, mGD, aGD, BFGS, dBFGS, SR1, lBFGS, else abort |
| `free_boundary_Q_spectral` | I | 5 | always | spectral condensation exponent |
| `free_boundary_epsilon_spectral` | R | 0.001 (single precision literal) | always | |
| `free_boundary_precond_boundary` | L | .TRUE. | always (forced .FALSE. for BFGS, dBFGS, SR1, lBFGS) | |
| `free_boundary_dt` | R | 0.1; ADAM: 1e-3 | all types | step size |
| `free_boundary_max_dt` | R | 1.0; ADAM: 1e-2; aGD: 0.1 | all types | max step |
| `free_boundary_beta1_adam` | R | 0.9 | ADAM | |
| `free_boundary_beta2_adam` | R | 0.999 | ADAM | |
| `free_boundary_beta_moment_GD` | R | 0.9 | mGD | stored in `beta1` |
| `free_boundary_n_grad_steps` | I | 0 | BFGS, dBFGS, SR1 | |
| `free_boundary_M_BFGS` | R | 0.001 | BFGS, dBFGS | |
| `free_boundary_m_updates_lBFGS` | I | 10 | lBFGS | |

The 0.001, 0.9, 0.999 literals without `_wp` are default-real constants widened to double (e.g. 0.9 -> 0.89999997615814...). Matching "up to rounding" is affected only at 1e-8 relative level; copy the single-precision value if bitwise-like behavior is needed (Q1).

## 3. Objects constructed

| Object | Call | Arguments |
|--------|------|-----------|
| `hmap` | `hmap_new(hmap, which_hmap)` | case 0: `which_hmap` read (default 1); case 1: 1 (hmap_RZ). Done in step 7. `hmap%nfp==-1` means "not fixed", then `nfp` is read. `hmap%n_max` used in `mn_nyq`. |
| `sgrid` | `sgrid%init(nElems, grid_type)` or `sgrid%init(nElems, grid_type, sgrid_rho)` | `grid_type==-1` -> custom with `rho` array of size nElems+1 |
| `X1_base` | `base_new(X1_base, X1X2_deg, X1X2_cont, sgrid, degGP, X1_mn_max, mn_nyq, nfp_loc, X1_sin_cos, .FALSE.)` | last arg `exclude_mn_zero` |
| `X2_base` | `base_new(X2_base, X1X2_deg, X1X2_cont, sgrid, degGP, X2_mn_max, mn_nyq, nfp_loc, X2_sin_cos, .FALSE.)` | |
| `LA_base` | `base_new(LA_base, LA_deg, LA_cont, sgrid, degGP, LA_mn_max, mn_nyq, nfp_loc, LA_sin_cos, .TRUE.)` | LA excludes m=n=0 |
| `hmap_auxvar` | `hmap_new_auxvar(hmap, X1_base%f%zeta_IP, hmap_auxvar, .FALSE.)` | zeta integration points; no second derivative |
| `Phi_profile` | `t_rProfile_poly((/0, Phi_edge/))` | linear, phi = Phi_edge*s |
| `chi_profile` | `iota_profile%antiderivative()`, then `coefs *= Phi_edge` | |
| `iota_profile`, `pres_profile` | `InitProfile` (poly/bspline/interpolation) or `vmec_iota_profile`, `vmec_pres_profile` | |
| `BFF` | `boundaryFromFile_new(BFF, boundary_filename)` | |
| minimizer | `new_minimizer(sf%minimizer, varsize_in=(X1%s%nbase, X2%s%nbase, LA%s%nBase, X1%f%modes, X2%f%modes, LA%f%modes), dt_initial=start_dt, MinType_in=MinimizerType, dW_allowed_in, DoCheckDistance, DoCheckAxis, outputIter, nlogScreen, logIter)` | |
| `free_b_minimizer` | `t_free_b_minimizer_*(modes_X1+modes_X2, ...)` | per type, section 2.4 |

`iota_profile` in the VMEC case is only set on MPIroot, same for `Phi_edge` (`Phi(nFluxVMEC)`, already normalized, no `/2pi`).
For VMEC runs `Phi_edge` is read from the VMEC readin and not divided by 2pi again.

Derived rules:
- `mn_nyq(1) = 1 + fac_nyq * max(X1_mn_max(1), X2_mn_max(1), LA_mn_max(1))`
- `mn_nyq(2) = 1 + fac_nyq * (max(X1_mn_max(2), X2_mn_max(2), LA_mn_max(2)) + hmap%n_max)`
- With `fac_nyq==-1`: `fac_nyq` is set to 2, the minimum is computed with the same formulas, `mn_nyq` is read, and only a warning is printed if below minimum.
- Proposals for `mn_max`/`sin_cos`: default `(2,0)`, `_cos_`/`_sin_`/`_sin_`. VMEC: `(mpol-1, ntor)`, and `_sincos_` x3 if `lasym`. Boundary file: `(BFF%m_max, BFF%n_max)`, `_sincos_` x3 if `BFF%lasym==1`. Boundary file overrides VMEC when both are active (it runs later), and sets `nfp_loc = BFF%nfp`.

## 4. BC type tables and derived integers

Constants (`defines.FPP`): `BC_TYPE_OPEN=1, NEUMANN=2, DIRICHLET=3, SYMM=4, SYMMZERO=5`, `NBC_TYPES=6`; `BC_AXIS=1, BC_EDGE=2`; `GRID_TYPE_CUSTOM=-1, UNIFORM=0, SQRT_S=1`; `_SIN_=1, _COS_=2, _SINCOS_=3`; `MN_ZERO=0, M_ODD=1, M_EVEN=2, M_ZERO=3, M_ODD_FIRST=4`; `BLEND_LEGACY=0, BLEND_COSM=1`.

| Table | Shape | Edge row (`BC_EDGE`) | Axis row (`BC_AXIS`) |
|-------|-------|----------------------|----------------------|
| `X1_BC_type` | `(1:2, X1_base%f%modes)` | `BC_TYPE_DIRICHLET` (3) | `X1X2_BCtype_axis(zero_odd_even(i))`; if 0: `-min(X1_base%s%deg+1, Xmn(1,i))` |
| `X2_BC_type` | `(1:2, X2_base%f%modes)` | `BC_TYPE_DIRICHLET` (3) | same with X2 base |
| `LA_BC_type` | `(1:2, LA_base%f%modes)` | `BC_TYPE_OPEN` (1) | `LA_BCtype_axis(zero_odd_even(i))`; if 0: `-min(LA_base%s%deg+1, Xmn(1,i))` |

- `X1X2_BCtype_axis(0:4)` and `LA_BCtype_axis(0:4)` are indexed by the class `zero_odd_even(i)` of each mode (values 0..4, constants above), filled from the 5 parameters.
- A negative axis BC `-k` is an m-dependent BC: the first k DOFs at the axis are zero (for m>deg: deg+1 DOFs). `sbase` interprets negative `BC_Type` (see `sbase.F90` test with `BC_Type(1)=-deg`).
- Note: an axis BC parameter that is explicitly 0 and a computed result of 0 are the same: for `m=0`, `-min(deg+1,0) = 0`, which is not a valid BC type constant. `BC_Type=0` is then used downstream (Q2).
- Warning (MPIroot, `nElems==1`, `m>deg`, `n==0` mode): "1-element spline with BC for m>deg" printed for X1 and X2 (not LA). Output only.
- `nDOF_X1 = X1_base%s%nBase * X1_base%f%modes`, same for X2, LA.
- `varsize_for_dofs(6)` as listed in section 3.
- `nElems`: local to InitMHD3D, not a module variable.

## 5. Module variables set (`MODgvec_MHD3D_Vars`)

| Variable | Shape / type | Set at |
|----------|--------------|--------|
| `which_init`, `which_hmap`, `init_BC`, `getBoundaryFromFile`, `MinimizerType`, `PrecondType`, `maxIter`, `outputIter`, `logIter`, `nlogScreen` | int scalars | |
| `init_fromBConly`, `init_LA`, `init_with_profile_iota`, `init_with_profile_pressure`, `init_average_axis`, `boundary_perturb`, `FreeBoundary`, `DoCheckDistance`, `DoCheckAxis` | logical scalars | `init_with_*`, `init_average_axis` only on MPIroot, and not assigned on all paths (Q4) |
| `boundary_perturb_type` (0/1), `boundary_perturb_depth` | int, real | |
| `dW_allowed`, `minimize_tol`, `start_dt`, `Phi_edge`, `mu_0`, `gamm`, `sgammM1` | real scalars | |
| `average_axis_move(2)` | real | only if `init_average_axis` |
| `sgrid` | `t_sgrid` | |
| `X1_base`, `X2_base`, `LA_base` | `t_base` (allocatable class) | |
| `hmap` | allocatable hmap object | |
| `hmap_auxvar(:)` | allocatable array of auxvar, size set by `hmap_new_auxvar` (depends on `zeta_IP`, `mn_nyq(2)` points; confirm in `hmap.F90`) | |
| `nDOF_X1/X2/LA` | int | |
| `X1_BC_type`, `X2_BC_type`, `LA_BC_type` | int `(2, modes)` | |
| `X1_b, X2_b, LA_b, X1_a, X2_a` | real `(modes)` of the respective base; only MPIroot | |
| `X1pert_b, X2pert_b` | real `(modes)`; only if `boundary_perturb OR FreeBoundary` | |
| `BFF` | boundary file object; only if `getBoundaryFromFile==1` | |
| `iota_profile`, `pres_profile`, `Phi_profile`, `chi_profile` | profile objects (poly/bspline); MPIroot | |
| Free-boundary vars: `Bext_squared(1:X1_base%f%mn_IP)`, `Force_b_X1(modes_X1)`, `Force_b_X2(modes_X2)`, `Precond_b_X1/X2 = 1`, `mode_scale_X1/X2 = exp(-sqrt(m^2+n^2))`, `gnorm_fb = xnorm_fb = 1e6` (single literal), `precond_boundary`, `free_b_minimizer`, `free_b_minimizer_type`, `beta1`, `beta2`, `Q_spectral`, `epsilon_spectral` | | only if `FreeBoundary` |
| `sf%minimizer` | `t_minimizer_mhd3d` | |

Not set here: `Fnorm_*`, `spectral_width` (declared in vars, set elsewhere).
In `mode_scale_*`, `Xmn(2,:)` is the n index including nfp (i.e. n*nfp), not divided by nfp.

## 6. Porting notes (C configuration struct)

```c
typedef struct {
  int    which_init;             /* whichInitEquilibrium */
  /* minimizer */
  int    minimizer_type, precond_type, max_iter, output_iter, log_iter, n_log_screen;
  double dW_allowed, minimize_tol, start_dt;
  int    do_check_distance, do_check_axis;
  int    free_boundary, fac_nyq, init_LA;
  /* hmap, flux */
  int    which_hmap, nfp;        /* nfp = -1 if not given */
  double phi_edge;               /* PHIEDGE / 2pi, or VMEC Phi(nFlux) */
  /* init */
  int    init_from_bc_only, init_bc;
  int    init_with_profile_iota, init_with_profile_pressure;
  int    get_boundary_from_file; char boundary_filename[256]; double scale_minor_radius;
  /* discretization */
  int    x1x2_deg, x1x2_cont, la_deg, la_cont, deg_gp;
  int    x1_mn_max[2], x2_mn_max[2], la_mn_max[2], mn_nyq[2];
  char   x1_sin_cos[9], x2_sin_cos[9], la_sin_cos[9];
  int    grid_type, n_elems; double *sgrid_rho;  /* n_elems+1 */
  int    x1x2_bc_axis[5], la_bc_axis[5];
  /* boundary */
  int    init_average_axis; double average_axis_move[2];
  int    boundary_perturb, boundary_perturb_type; double boundary_perturb_depth;
  /* profiles */
  profile_cfg iota, pres;  /* type, scale, coefs, knots, vals, rho2, bc_type[2], bc_vals[2] */
  /* free boundary */
  fb_cfg fb;
} mhd3d_config;
```

Notes:
1. Key lookup for modes: build `"%s(%d;%d)"` with `n/nfp`, no blanks (the Fortran format `I4` gives blank-padded numbers; `remove_blanks` strips them, so `"(2;-1)"`). Lookups are case-insensitive in the Fortran reader (check `ReadInTools`, Q5).
2. Provide a "proposal vs. required" API: `get_int(name, has_default, default)`. Mandatory = abort with a message.
3. Keep the proposals reset at the start of every init call (no static state).
4. `mu_0 = 2e-7*TWOPI`, `gamm=0`, `sgammM1=-1`.
5. Order: do not move `hmap_new` after `mn_nyq`; `nfp_loc` is final only after the boundary file step.
6. Stored arrays are column-major in Fortran `(1:2,modes)`; in C use `bc[mode*2 + {0,1}]` or two arrays `bc_axis[modes]`, `bc_edge[modes]`. Document the choice; index 0 = axis, 1 = edge.
7. Fortran 1-based `iMode` loops: `sin_range(1)+1..sin_range(2)` -> C `for i = sin_range[0]; i < sin_range[1]; i++`.
8. Profile object: a polynomial or bspline with `eval`, `deriv`, `antiderivative`. `chi` = antiderivative of iota times `Phi_edge`. For the bspline antiderivative see `rProfile_bspl` (outside this scope).
9. Single-precision literals (`0.001`, `0.9`, `0.999`, `1e6`, `1e-3_wp` is double): write them as `(double)0.001f` only if the free-boundary path must match to 1e-8; otherwise use double.
10. Skip all `SWRITE` output unless logs are compared; only WARNINGs matter for behavior and none abort.

## 7. Open questions

| # | Question |
|---|----------|
| Q1 | Free-boundary single-precision literals (`0.001`, `0.9`, `0.999`): widen from float or use exact double? Affects 1e-8 relative only. |
| Q2 | For `m=0` modes with automatic axis BC, `-1*MIN(deg+1, 0) = 0`. How does `sbase` treat `BC_Type=0` (also negative -0)? Check `sbase.F90` `applyBCtoDOF` default branch and `nDOF_BC` indexing (index 0 vs 1..6). |
| Q3 | For `interpolation` profiles, `profile_scale` multiplies the spline coefficients after interpolation (linear, so same as scaling `vals`). Confirm `interpolate_cubic_spline` is linear in `vals` with BC values: scaling does not scale `BC_vals` before interpolation, so BC derivative values are effectively scaled too. Probably intended, but verify. |
| Q4 | `init_with_profile_iota/pressure` and `init_average_axis` are read on MPIroot only; non-root ranks keep stale values. Irrelevant for serial C. |
| Q5 | Parameter-file parser details (case-insensitivity, `quiet_def_in`, array syntax, `GETREALALLOCARRAY`) belong to `ReadInTools`; not covered here. |
| Q6 | Size and contents of `hmap_auxvar` and `hmap%nfp`, `hmap%n_max` per hmap type: see `hmap_new` in `hmap.F90`. |
| Q7 | `getBoundaryFromFile==1` with `which_init==1`: boundary-file `nfp` replaces VMEC `nfp` without checking `Phi_edge` or VMEC modes; keep as is. |
| Q8 | Line 17 check `MAXVAL(ABS(INT(xn)/nfp_loc))` uses integer division; replicate with C integer division (truncation toward zero, same as Fortran `INT`/`/`). |
| Q9 | `X1X2_BCtype_axis` positive values other than 0 (1..5) are passed unchanged as BC types; no validation. |
