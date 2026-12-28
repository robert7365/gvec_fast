# Design: MHD3D initial solution (mhd3d.F90) and boundaryFromFile.F90

Source (read-only): `upstream/src/functionals/mhd3d/mhd3d.F90` (abbrev. **M**), `upstream/src/readstate/boundaryFromFile.F90` (**B**).
Line numbers refer to the pinned source. Fbase/sbase/hmap details: see `design_fbase_base.md`, `design_sbase_sgrid.md`, `design_hmap.md`.
`InitMHD3D` (M:50-497) is excluded, see `design_mhd3d_init.md`; only the parts of it that feed the boundary are noted in sections 2 and 3.
Not part of the initial-solution path and not documented here: `InitFreeBoundary` (M:499), `InitProfile` (M:600), `update_boundary_MHD3D` (M:1341, free boundary only), `MinimizeMHD3D` (M:1442, thin wrapper), `FinalizeMHD3D` (M:1489, deallocation only).

## 1. Routines and call order

| Step | Routine | File:line |
|---|---|---|
| 0 | `InitMHD3D` fills `X1_a,X2_a,X1_b,X2_b` (params or BFF) | M:371-433 (BFF call M:430) |
| 1 | `InitSolutionMHD3D(sf,RestartFile_in,do_WriteState_in)` | M:711-819 |
| 1a | restart: `RestartFromState(file,dofs(0))` then `InitSolution(dofs(0),-1)` | M:757-758 |
| 1b | no restart: `InitSolution(dofs(0),which_init)` (MPIroot only) | M:760 |
| 1c | `InitSolution` -> optionally `InitAverageAxis` | M:896-1132; calls at M:942 (which_init=0), M:992 (VMEC) |
| 1d | `AddBoundaryPerturbation(dofs(0),depth,type)` if `boundary_perturb` | M:763; routine M:1242-1339 |
| 1e | `par_Bcast(X1)`, `par_Bcast(X2)` | M:767-768 |
| 1f | `Init_LA_from_Solution(dofs(0))` if `init_LA` (default T), else `par_Bcast(LA)` | M:771-774; routine M:1139-1236 |
| 1g | `dofs(-1),(-2),(-3)%set_to(dofs(0))` | M:776-778 |
| 1h | `InitProfilesGP()`, `EvalEnergy(dofs(0),.TRUE.,JacCheck=2)`, abort codes -1,-2,-3 on bad Jacobian | M:781-800 |
| 1i | `dofs(-3)=dofs(0)`; `WriteState(dofs(0),0)`; `EvalForce`; `Analyze` | M:~802-815 (outside scope: IO/analysis) |

Helper: `get_iMode(varname,mn,nfp)` M:826-841 (parameter-name builder, section 3).
`BFF` (type `t_boundaryFromFile`) is a module variable in `MODgvec_MHD3D_Vars`, allocated on MPIroot only.

## 2. Boundary from file (getBoundaryFromFile=1)

### 2.1 Parameters and call chain (all in InitMHD3D, M:197-262, M:430)
- Params: `getBoundaryFromFile` (default -1 = off), `boundary_filename` (required), `scale_minor_radius` (default 1.0).
- MPIroot: `boundaryFromFile_new(BFF,fn)` -> `bff_init` (B:~85) -> `ncfile_init(nc,file,"r")`, `ReadNETCDF` (B:139-178), `initialized=T`.
- Then `nfp_loc=BFF%nfp` (info message if different), `proposal_mn_max=(/BFF%m_max,BFF%n_max/)`; if `BFF%lasym==1` then X1, X2 and LA sin_cos proposals become `_sincos_`. (symmetric: defaults from InitMHD3D, see design_mhd3d_init.md.) Broadcast of nfp_loc/proposals follows (M:258-262).
- After bases exist, MPIroot: `BFF%convert_to_modes(X1_base%f,X2_base%f,X1_b,X2_b,scale_minor_radius)` (M:430). With BFF active, `X1_b_sin/cos` keys are NOT read (branch M:399 vs 430), regardless of `init_BC`. `X1_a/X2_a` still read from params when `init_BC` is 0 or 2 (M:383-398). Note this: with `which_init=0`, `init_BC=2` always.

### 2.2 netCDF content read by ReadNETCDF (B:139-178), in this order
| Name | Type | Notes |
|---|---|---|
| `NFP` | int scalar | |
| `boundary/lasym` | int scalar | 0 symmetric, 1 asymmetric |
| `boundary/ntheta` | int scalar | |
| `boundary/nzeta` | int scalar | |
| `boundary/m_max` | int scalar, optional | `m_max=MIN(file,(ntheta-1)/2)`; if absent `(ntheta-1)/2` (integer division) |
| `boundary/n_max` | int scalar, optional | `n_max=MIN(file,(nzeta-1)/2)`; if absent `(nzeta-1)/2` |
| `boundary/theta(:)` | real 1D, size ntheta | half grid `(i+0.5)/ntheta*2pi` (not verified, only theta(1) is used) |
| `boundary/zeta(:)` | real 1D, size nzeta | one field period, only `zeta(1)` used as start |
| `boundary/X(::)` | real 2D (ntheta,nzeta) | Fortran order, theta fastest |
| `boundary/Y(::)` | real 2D (ntheta,nzeta) | |
The `axis/*` group is NOT read here. File is closed (B:177) at the end of ReadNETCDF. Array name syntax `"boundary/X(::)"` is the `t_ncfile` convention in `src/io/io_netcdf.F90` (see `design_io_formats.md`; verify dimension order when porting with the C netCDF API: Fortran (ntheta,nzeta) = C `[nzeta][ntheta]`).

### 2.3 bff_convert_to_modes (B:188-264)
1. abort `InvalidParameterError` if `sf%nfp /= x1_fbase_in%nfp` (B:209).
2. `mn_max_pts=((ntheta-1)/2,(nzeta-1)/2)`.
3. X1: if `ALL(x1_fbase_in%mn_max <= mn_max_pts)` (B:220):
   - `X_fbase = t_fBase(x1_fbase_in%mn_max, (ntheta,nzeta), nfp, sin_cos_map(x1_fbase_in%sin_cos), x1_fbase_in%exclude_mn_zero)` (fbase_new args: mn_max, mn_nyq=(ntheta,nzeta), nfp, sin_cos, exclude_mn_zero).
   - `X1_b = X_fbase%initDOF( RESHAPE(X*scale_minor_radius,(/ntheta*nzeta/)), thet_zeta_start=(/theta(1),zeta(1)/) )` (B:222).
   - else (target base larger in any direction): `X_fbase` built with `mn_max_pts`, `xydofs(1,:)=X_fbase%initDOF(...)` (B:227), then `x1_fbase_in%change_base(X_fbase,1,xydofs,X12dofs)` (B:228), `X1_b=X12dofs(1,:)` (zero padding of extra modes).
4. X2 the same with `Y`, `Y_fbase`, `x2_fbase_in` (B:233-243).
5. Scaling: `X*scale_minor_radius` is evaluated BEFORE the projection (multiplies the point values, not the DOFs).
6. Check (print only, no abort): builds `xn(2,i)` with theta fastest (`i` loops nzeta outer, ntheta inner) = (theta(mIP),zeta(nIP)); prints `MAXVAL(|evalDOF_xn(n,xn,0,X1_b)/scale - RESHAPE(X)|)` and the same for X2 (B:256-261). Not needed for results; useful as a regression check (dump D1).
Comparison of mn_max uses fbase's stored `mn_max` (not modes). `mn_nyq` for the temporary base equals the file grid, so `initDOF` is an exact DFT-type projection on the file's point set; point ordering is theta fastest and the phase origin comes from `thet_zeta_start`.

## 3. Boundary from parameters (getBoundaryFromFile = -1)
M:399-429, only if `init_BC` is 1 or 2 (edge) / 0 or 2 (axis, M:383-398), MPIroot only.
- For each X1/X2, for `iMode` in `sin_range(1)+1..sin_range(2)` and then `cos_range(1)+1..cos_range(2)`: `X1_b(iMode)=get_iMode('X1_b_sin'|'X1_b_cos', Xmn(:,iMode), nfp)`; same for `X2_b_*`, `X1_a_*`, `X2_a_*`. Also `X1pert_b_*`, `X2pert_b_*` (M:466-484, only if `boundary_perturb`).
- `get_iMode` (M:826-841): key string = `TRIM(var)//"("//I4(m)//";"//I4(n/nfp)//")"` with all blanks removed, i.e. `X1_b_cos(1;-2)`; `n` stored in `Xmn(2,:)` is a multiple of nfp, key uses `n/nfp` (integer division). Default 0.0 (quiet). Value via `GETREAL`. The key lookup is a parameter-file dictionary (case-insensitive in ReadInTools; see `design_io_formats.md`).
- Arrays are zero-initialised first (M:381-385). Modes not in sin/cos range of the base stay 0.

## 4. Initial guess, interior (InitSolution, M:896-1132)
Called with `which_init_in` = 0 (parameter file / BFF), 1 (VMEC), or -1 (restart). Only MPIroot. `X1_gIP(nBase,modes)`, `X2_gIP`, `LA_gIP` are zeroed at entry (M:929).

### 4.1 which_init=0 (production)
- (optional) `InitAverageAxis` overwrites `X1_a,X2_a` (section 5).
- `init_fromBConly=T` (M:134), so the interpolation block runs (M:1038-1077), per mode `iMode`, `s=X1_base%s%s_IP(:)` (sbase interpolation points; see design_sbase_sgrid.md), `m=Xmn(1,iMode)`:
  | `zero_odd_even(iMode)` | `X1_gIP(:,iMode)` |
  |---|---|
  | `MN_ZERO`, `M_ZERO` | `(1-s**2)*X1_a(iMode) + s**2*X1_b(iMode)` (exact form: `(1.0_wp-(s_IP(:)**2))*a + (s_IP(:)**2)*b`) |
  | `M_ODD_FIRST` | `s*X1_b(iMode)` |
  | default (`M_ODD`, `M_EVEN`) | `s*X1_b(iMode)`, then loop `i_m=2..m`: `X1_gIP = X1_gIP*s` (repeated multiplication, NOT `s**m`; keeps rounding identical) |
  The same for X2 with `X2_base`, `X2_a`, `X2_b` (M:1060-1076). `s**2` is the Fortran integer power (= `s*s`).
- Then for each mode (M:1078-1092 for X1, M:1094-1111 for X2):
  - `BC_val = (X1_a(iMode), X1_b(iMode))` for `MN_ZERO,M_ZERO`; else `(0, X1_b(iMode))`. Layout is (axis, edge).
  - `U_init%X1(:,iMode) = X1_base%s%initDOF(X1_gIP(:,iMode))` (M:1089), i.e. spline interpolation of values at `s_IP`.
  - `X1_base%s%applyBCtoDOF(U_init%X1(:,iMode), X1_BC_type(:,iMode), BC_val)` (M:1091). `X1_BC_type(1:2,modes)`: edge = `BC_TYPE_DIRICHLET`; axis = `X1X2_BCtype_axis(zero_odd_even)` where default 0 maps to `-MIN(deg+1, m)` (M:313-346; set in InitMHD3D).
- LA (M:1113-1131): `MN_ZERO` modes -> `U_init%LA(:,iMode)=0`. Other modes: `LA_gIP` (zero) -> `LA_base%s%initDOF` (M:1126) -> `applyBCtoDOF` with `BC_val=(0,0)` and `LA_BC_type` (M:1128). Note: here `applyBCtoDOF` is NOT called for the `MN_ZERO` modes (it is in `Init_LA_from_Solution`, section 6; harmless for zero DOFs, but keep the order).
- Message branch (M:1114-1123) only prints.

### 4.2 which_init=1 (VMEC; non-production, brief)
Axis from VMEC at `rho=0` if `init_BC in {-1,1}`; edge at `rho=1` if `init_BC in {-1,0}`: `X1_a/X1_b` (cos_range: `Rmnc`; sin_range on lasym: `+Rmns`), `X2_*` (sin_range: `Zmns`; cos_range on lasym: `+Zmnc`) by `VMEC_EvalSplMode(Xmn(:,iMode),0,rho,spl)` (vmec.F90:406). If `.NOT.init_fromBConly` the interior comes directly from VMEC splines at `s_IP` (M:995-1036, LA from `lmns/lmnc`); otherwise as 4.1. Port only if needed (needs VMEC readin).

### 4.3 Boundary-perturbation (optional, M:1242-1339; `boundary_perturb`, default F)
Per mode: `X1_b += X1pert_b`; `X1pert_gIP(s) = blend(s,depth,m)*X1pert_b(iMode)`; `U_init%X1(:,iMode) += X1_base%s%initDOF(X1pert_gIP)`; same for X2; then BCs re-applied exactly as in 4.1 (`BC_val` from the updated `X1_b`, `X1_a`).
`blend`: legacy (`blend_type==BLEND_LEGACY`): `exp(-4*((s-1)/depth)**2)`; cosm: with `shift=1-depth`, if `s>=shift`: `(cos(((s-shift)/(1-shift)-1)*pi)/2+0.5)**m`; else `1` if `m==0` else `0`. Defaults: `boundary_perturb_type="legacy"`, `boundary_perturb_depth=0.6` (M:454-462).

## 5. InitAverageAxis and axis guess (M:852-890)
Enabled by `init_average_axis` (default F; read M:371), shifts `average_axis_move(1:2)` (`average_axis_move_X1/X2`, default 0). Ignored on restart (message M:938-940). Axis guess otherwise: `X1_a,X2_a` come from params (`X1_a_cos(m;n)`, default 0; section 3) when `init_BC` in {0,2}. There is no other automatic axis guess for which_init=0.

Algorithm (all on the fbase NYQ grid of X1_base, `m_nyq=mn_nyq(1)`, `n_nyq=mn_nyq(2)`; the code uses X1's sizes also for X2, so X1 and X2 must have equal `mn_nyq`):
1. `X1_b_IP(m_nyq,n_nyq) = RESHAPE(X1_base%f%evalDOF_IP(0,X1_b),(m_nyq,n_nyq))`; `X2_b_IP` likewise (IP ordering: theta index fastest).
2. For each `i_n=1..n_nyq` (polygon in theta through the boundary points of that zeta plane, closed):
   ```
   dl   = X1(m_nyq)*X2(1) - X1(1)*X2(m_nyq)         ! closing edge, last->first
   lint = dl
   x1int= (X1(m_nyq)+X1(1))*dl
   x2int= (X2(m_nyq)+X2(1))*dl
   for i_m=2..m_nyq:
      dl   = X1(i_m-1)*X2(i_m) - X1(i_m)*X2(i_m-1)   ! (first assignment of dl with SQRT(...) at M:880 is dead code, overwritten; do not port)
      lint+= dl
      x1int+= (X1(i_m-1)+X1(i_m))*dl
      x2int+= (X2(i_m-1)+X2(i_m))*dl
   X1_b_IP(:,i_n) = x1int/(3*lint) + average_axis_move(1)
   X2_b_IP(:,i_n) = x2int/(3*lint) + average_axis_move(2)
   ```
   (polygon centroid: `lint = 2*Area`, `c = sum/(6A) = sum/(3*lint)`; sum order and the closing term FIRST are as above.)
3. `X1_a = X1_base%f%initDOF(RESHAPE(X1_b_IP,(/mn_IP/)))`; `X2_a = X2_base%f%initDOF(...)` (M:887-889). Result is an n-dependent function; m>0 entries are roundoff-size values (not used, since `X_a` is read only for `MN_ZERO`/`M_ZERO`, but they are overwritten in `X_a`, so the dump D4 should compare only m=0 modes with absolute tolerance).
Caveat: the axis is only used at `s=0` BC and in the `(1-s^2)` blend for m=0 modes.

## 6. Lambda initialisation (Init_LA_from_Solution, M:1139-1236)
Called if `init_LA` (default T, M:130) after `X1,X2` are final (and broadcast). Passed to `lambda_solve` (lambda_solve.F90:30), per radial interpolation point `is`:
1. On MPIroot, for `is=1..nBase` (nBase=`LA_base%s%nBase`): `rhopos=MIN(1-1e-12, MAX(1e-4, s_IP(is)))` with `s_IP=LA_base%s%s_IP`; `phiPrime(is)=Phi_profile%eval_at_rho(rhopos,deriv=1)`, `chiPrime(is)=chi_profile%eval_at_rho(rhopos,deriv=1)` (M:1180-1184). Broadcast.
2. `hmap_new_auxvar(hmap, X1_base%f%x_IP(2,:), hmap_xv, .FALSE.)` (M:1194): auxvariables of the map on the zeta positions of all IP points (size mn_IP), no 2nd derivative.
3. Radial loop over `is=ns_str..ns_end`, `ns_str=(nBase*myRank)/nRanks+1`, `ns_end=(nBase*(myRank+1))/nRanks` (integer division; serial: 1..nBase):
   `lambda_Solve(rhopos, hmap, hmap_xv, X1_base, X2_base, LA_base%f, U_init%X1, U_init%X2, LA_gIP(is,:), phiPrime(is), chiPrime(is))` (M:1197), where `rhopos` is the CLIPPED value recomputed for each `is`. Output `LA_gIP(is,1:modes)` (point values of the lambda modes at `s=rhopos`; the rest of lambda_solve is documented elsewhere).
4. MPI reduce (SUM, per rank's mode block); for `iMode=modes_str..modes_end`: `MN_ZERO` -> `U_init%LA(1:nBase,iMode)=0`, else `LA_base%s%initDOF(LA_gIP(1:nBase,iMode))`; then ALWAYS `applyBCtoDOF(U_init%LA(:,iMode),LA_BC_type(:,iMode),(0,0))`; then Bcast (M:1215-1232). Serial C: skip MPI calls, loop all modes.
Note: `Init_LA_from_Solution` evaluates at the clipped `rhopos` (1e-4 at the axis point and `1-1e-12` at the edge), not at `s_IP` exactly. The previous (commented) variant at M:1200-1214 is dead code.

## 7. Restart path differences
- `InitSolutionMHD3D`: `RestartFromState(file, dofs(0))` (reads X1,X2,LA from state file; in `src/readstate/restart.F90`, not documented here), then `InitSolution(dofs(0),-1)`.
- `InitSolution(-1)`: `X1_a=X1(1,:)`, `X2_a=X2(1,:)`, `X1_b=X1(nBase,:)`, `X2_b=X2(nBase,:)` (all modes, M:932-936); `init_average_axis` ignored (warning); skips the interpolation block (M:1038 guard `which_init_in/=-1`), skips all `initDOF` calls (guards at M:1089, 1109?, 1126) and only re-applies `applyBCtoDOF` to the restart DOFs with `BC_val` built from the extracted `a,b`; LA `MN_ZERO` modes set to 0 and BC (0,0) applied to the others.
- Boundary parameters (params or BFF) are still read in InitMHD3D but are overwritten by the restart values.
- `boundary_perturb` is still applied after a restart (M:763).
- `Init_LA_from_Solution` still runs if `init_LA` is T (default), so LA of the restart file is discarded; if `init_LA=F` the restart LA is used (Bcast, M:774).
- A restart can have a different X1 base; no such check is in these routines (verify in restart.F90).

## 8. External calls, OpenMP regions
- No `!$OMP` directives in any routine in scope (only `!$ USE omp_lib`, M:829, 909, 1147). Serial except MPI.
- MPI: `par_barrier`, `par_Bcast` (X1,X2,LA, profiles, nfp, proposals), `par_Reduce(SUM)`. Not needed in a serial port (treat as no-ops with nRanks=1, myRank=0).
- External/other-module calls to port or stub:
  - ReadInTools: `GETINT/GETLOGICAL/GETREAL/GETSTR`, `remove_blanks`
  - `t_ncfile`: `ncfile_init`, `get_scalar`, `var_exists`, `get_array` (1D/2D), `closefile`
  - `t_fBase`: `fBase_new`, `initDOF`, `change_base`, `evalDOF_xn`, `evalDOF_IP`, `sin_cos_map`; fields `mn_max, modes, nfp, sin_cos, exclude_mn_zero, Xmn, zero_odd_even, sin_range, cos_range, mn_nyq, mn_IP, x_IP`
  - `t_sbase`: `initDOF`, `applyBCtoDOF`, `s_IP`, `nBase`, `deg`
  - `hmap_new_auxvar`, `Phi_profile%eval_at_rho`, `chi_profile%eval_at_rho`, `lambda_Solve`
  - VMEC: `VMEC_EvalSplMode` (VMEC path only)
  - `RestartFromState`, `WriteState`, `Analyze`, `InitProfilesGP`, `EvalEnergy`, `EvalForce` (outside this doc)
- Constants: `MN_ZERO, M_ZERO, M_ODD_FIRST, M_ODD, M_EVEN` (zero_odd_even classification), `BC_TYPE_DIRICHLET`, `BC_AXIS=1`, `BC_EDGE=2` (verify values in `MODgvec_MHD3D_Vars`/globals), `BLEND_LEGACY/COSM`.

## 9. Dump points (suggested; same names/shapes in Fortran ref and C)
| ID | File:line | Variable | Shape (Fortran order) |
|---|---|---|---|
| D0 | B:177 (after read) | `X`, `Y`, `theta`, `zeta`, `nfp,lasym,ntheta,nzeta,m_max,n_max` | (ntheta,nzeta); scalars |
| D1 | B:222/227 | `X1_b` or `xydofs` (before change_base) | (modes) / (1,modes_X) |
| D2 | M:430 (after convert) | `X1_b`, `X2_b` | (X1_base%f%modes), (X2_base%f%modes) |
| D3 | M:398 (after param read) | `X1_a`, `X2_a`, `X1_b`, `X2_b` (param path) | (modes) |
| D4 | M:887-889 | `X1_b_IP`, `X2_b_IP` (per-plane centroid) and `X1_a`, `X2_a` | (m_nyq,n_nyq); (modes) |
| D5 | M:1077 (after interpolation block) | `X1_gIP`, `X2_gIP` | (nBase,modes) |
| D6 | M:1111 (end of X1/X2 loops) | `U_init%X1`, `U_init%X2` | (nBase_X1,modes_X1), (nBase_X2,modes_X2) |
| D7 | M:1131 | `U_init%LA` (pre-lambda-solve) | (nBase_LA,modes_LA) |
| D8 | M:1180-1184 | `phiPrime`, `chiPrime` | (nBase_LA) |
| D9 | M:1199 (after radial loop) | `LA_gIP` | (nBase_LA,modes_LA) |
| D10 | M:1232 (end) | `U_init%LA` | (nBase_LA,modes_LA) |
| D11 | M:769 | `dofs(0)%X1,X2,LA` after Bcast | as above |
| D12 | M:1272 (after perturbation, if on) | `U_init%X1`, `X2` | as D6 |
| D13 | M:784 | `JacCheck`, `W_MHD3D` | scalars |

## 10. Open questions
1. `Xmn(2,:)` sign/size conventions in `get_iMode` (`n/nfp` integer division; negative n) — confirm with fbase doc and the `X1_b_cos(m;n)` test inputs.
2. `bff_init` signature/lines B:85-100 not re-read in detail; netCDF dimension order for C (`get_array` with `"(::)"`) must be verified against `io_netcdf.F90`.
3. `RestartFromState` (`restart.F90`) behaviour with different bases not checked.
4. `init_BC` with `getBoundaryFromFile=1` and `which_init=1`: VMEC edge (`init_BC in {-1,0}`) overwrites BFF `X1_b`. Not relevant for production (which_init=0), but the order is: BFF at M:430, VMEC overwrite in InitSolution.
5. `InitAverageAxis` uses X1's `mn_nyq` for X2 arrays; fine as long as both are built from the same `mn_nyq` (they are, M:271-272).
6. In `InitAverageAxis`, `X_a` m>0 modes are roundoff noise; the comparison must use an absolute tolerance there.
7. Line numbers marked `~` (M:802-815, B:85, restart guards at 1109) are approximate.
8. `BC_AXIS/BC_EDGE` numeric values and `applyBCtoDOF` semantic for negative axis BC types: see design_sbase_sgrid.md; confirm.
