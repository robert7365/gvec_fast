# Design: SFL / Boozer / PEST port (GVEC Fortran -> C)

**Status (26 December 2026): implemented** in `src/sfl_boozer.{h,c}` and `gvec_lib_boozer_*`, see `PORT_PLAN.md` section 15. This note was written before the port. Differences to the proposal in section 6: the C API is the one in `src/sfl_boozer.h` (names `gvec_sfl_boozer_*`, `gvec_st_init_boozer`, `gvec_st_get_boozer`), indices at the library boundary follow the Fortran (`irho` 1-based for `find_angles_irho`, 0-based for `evaluate_boozer_list_tz_all`), Newton uses the open questions' answer from `newton.F90` (2D: 50 iterations, bounds and max step clamping, no retry), the Itor/Ipol reduction is sequential, and `transform_sfl` (section 3.6) is not ported. The open questions about `NewtonRoot2D`, `projectIPtoDOF`, `change_base` and the `sin_cos` strings were answered by reading the sources and by the bit comparison (note: pygvec passes `"_sin_cos_"` for `sincos`, which the Fortran `fBase` matches as `_sin_`, so that option builds a sine-only basis; the C port reproduces this). The integer kind question was settled empirically: `irho` is passed as 4-byte integers and the results are bit-identical.

Sources (pinned, `gvec_c/upstream/`): `src/transform_sfl/sfl_boozer.F90`, `src/transform_sfl/transform_sfl.F90`,
`src/pygvec/state.F90` (lines ~1285-1395), `python/gvec/core/state/_sfl.py`, plus
`src/functionals/mhd3d/lambda_solve.F90` (`Lambda_setup_and_solve`) and `src/globals/linalg.F90` (`SOLVE`).
Note: `design_fbase_base.md`, `design_sbase_sgrid.md`, `design_hmap.md` were NOT found in `gvec_c/docs/` when this was written; references to them below are by assumed content (fbase API, hmap API) and must be reconciled.

## 1. Call chain: `state.evaluate_sfl` -> Fortran

Note: the Python module has no function named `evaluate_sfl`. The public entry points in `_sfl.py` are `get_boozer`, `get_boozer_angles`, `evaluate_boozer_list_tz_all`, `get_pest_angles`. All are `@with_binding` methods of the state. Fortran side is in `pygvec/state.F90` and uses globals `X1_base, X2_base, LA_base, hmap, iota_profile, Phi_profile, functional%minimizer%vars%dofs(0)%{X1,X2,LA}`.

| Python | Fortran call | Args / shapes (Fortran column-major) |
|---|---|---|
| `get_boozer(rho, MNfactor=5, M, N, M_nyq, N_nyq, sincos, recompute_lambda)` | `init_boozer(mn_max(2), mn_nyq(2), sin_cos(8), nrho, rho_pos(nrho), relambda)` returns `t_sfl_boozer`; then `get_boozer(sfl_boozer)` | `sin_cos` strings: `" _sin_"`, `" _cos_"`, `"_sincos_"` (Python), blank-padded to CHARACTER(8). Python `sincos="sin"` -> `" _sin_"`. |
| (inside `init_boozer`) | per rho: `iota=iota_profile%eval_at_rho(rho)`, `phiPrime=Phi_profile%eval_at_rho(rho,deriv=1)`; calls `t_sfl_boozer(mn_max,mn_nyq,nfp,sin_cos,hmap,nrho,rho_pos,iota,phiPrime,relambda)` | `nfp` is a state global. Default-real kind (=wp via compile flags `-fdefault-real-8`; verify). |
| (inside `get_boozer`) | `sfl_boozer%get_boozer(X1_base,X2_base,LA_base, X1dofs(nbase,modes), X2dofs, LAdofs)` = `Get_Boozer_sinterp` | Fills `sf%lambda(nu_modes,nrho)`, `sf%nu(nu_modes,nrho)`. |
| `get_boozer_angles(sfl_boozer, tz_list(2,n), rad=None)` | no state call; methods of the object: `find_angles(n, tz(2,n), out(2,n,nrho))` or `find_angles_irho(irho(1-based), n, tz, out(2,n))` | `rad` 0-based in Python, `irho=rad+1`. Same (theta_B,zeta_B) list on all surfaces. |
| `evaluate_boozer_list_tz_all(sfl_boozer, 'LA'/'NU', rad(n_s) int64, thetazeta(2,n_tz))` | `evaluate_boozer_list_tz_all(obj, n_s, n_tz, irho(n_s), thetazeta, Qsel(2), Q, dQ_dthet, dQ_dzeta, dQ_dtt, dQ_dtz, dQ_dzz)` | Six outputs each `(n_s, n_tz)`. Uses column `irho(i)+1` (rad is 0-based). Evaluates with `nu_fbase%evalDOF_xn(n_tz, thetazeta, deriv, dofs)` for derivs 0, THET, ZETA, THET_THET, THET_ZETA, ZETA_ZETA. Python passes `rad` as int64; Fortran dummy is default INTEGER: check int kind. |
| `get_pest_angles(rho(n_s), tz_list)` | `find_pest_angles_2D(n_s, s(n_s), n_tz, tz_pest(2,n_tz), tz_out(2,n_tz,n_s))` | per s: `LA(:,i_s)=LA_base%s%evalDOF2D_s(s,modes,0,LA_dofs)` (OMP loop), then `find_pest_angles(n_s, LA_base%f, LA, n_tz, tz_pest, tz_out)`. For 3D input `(2,n,nrho)` Python calls it one rho at a time. Python returns `tz_out[0,:,:]` (theta only, shape `(n_tz,n_s)`). No rho clamp here, unlike Boozer (rho in [1e-4,1] enforced by Python and by `sfl_boozer_new`; PEST allows [0,1]). |

Python-side default/validation logic (must be reproduced or left in the Python wrapper):
`M_max,N_max = get_mn_max()`; `_,M_nyq_LA,N_nyq_LA = get_integration_points_num("LA")`; `M=MNfactor*M_max`, `N=MNfactor*N_max`; `M_nyq=max(4M+1, M_nyq_LA)`, `N_nyq=max(4N+1, N_nyq_LA)`; require `M>=M_max`, `N>=N_max`, `M_nyq >= min(2M+1, M_nyq_LA)`, same for N.

`transform_sfl.F90` (`t_transform_sfl`, `BuildTransform_SFL`) is NOT reached from `_sfl.py`. It is used by the standalone tools (`whichSFLcoord` 1=PEST, 2=Boozer) that write SFL-coordinate splines. Section 3.6 covers it; port priority is lower (see section 8).

## 2. Data structures

`t_sfl_boozer` (sfl_boozer.F90):

| Field | Type / shape | Meaning |
|---|---|---|
| `initialized` | logical | set in `new`, cleared in `free` |
| `nrho` | int | number of surfaces |
| `relambda` | logical | default `.TRUE.`; recompute lambda from J^s=0 on nu basis; `.FALSE.` uses equilibrium LA |
| `nu_fbase` | `t_fbase` | built as `t_fBase(mn_max, mn_nyq, nfp, sin_cos, exclude_mn_zero=.TRUE.)`; shared basis for lambda and nu |
| `rho_pos, iota, phiPrime` | real(nrho) | profile values at rho_pos |
| `lambda, nu` | real(nu_fbase%modes, nrho) | Fourier DOFs per surface (mode index fastest) |
| `hmap` | pointer to hmap | state's map (borrowed, not owned) |
| `hmap_xv(:)` | hmap auxvar array, size `nu_fbase%mn_IP` | from `hmap_new_auxvar(hmap, nu_fbase%x_IP(2,:), hmap_xv, .TRUE.)`, zeta-dependent aux data at each integration point |

Local helpers: `t_newton_Root2D_boozer` (fields `AB_fbase_in*`, `A_in*`, `B_in*`, `x0(2)`; methods `FR`, `dFR`), `t_newton_Root1D_FdF_pest` (`LA_fbase_in*`, `LA_in*`, `zeta`; method `FRdFR`).

`t_transform_sfl` (transform_sfl.F90): `whichSFLcoord`, `fac_nyq=4`, `mn_max(2)`, `deg`, `continuity`, `degGP`, `nfp`, `mn_nyq(2)`, `mn_nyq_booz(2)`, `X1sfl_sin_cos`, `X2sfl_sin_cos`, `GZ_sin_cos`, `booz_relambda`, `to_angle_method`, `sgrid_sfl`, `hmap*`, bases `X1sfl_base, X2sfl_base, GZ_base, GZsfl_base`, arrays `X1sfl, X2sfl, Gthet, GZ, Gtsfl, GZsfl` (each `(nBase_s, modes)`), `booz` (`t_sfl_boozer`), profile function pointers `eval_phiPrime`, `eval_iota`.

## 3. Algorithm

### 3.1 Definitions
Boozer: `theta_B = theta + lambda + iota*nu`, `zeta_B = zeta + nu`. PEST: `theta* = theta + lambda`, `zeta* = zeta`. All Fourier functions are in the `nu_fbase` (m=n=0 excluded) with the same nfp.

### 3.2 `Get_Boozer_sinterp` (per rho, sequential loop over `irho`)
Setup once:
1. `mn_max, mn_nyq` from `nu_fbase`; `mn_IP = nu_fbase%mn_IP`; `modes = nu_fbase%modes`; `dthet_dzeta = nu_fbase%d_thet * nu_fbase%d_zeta`.
2. Abort if `nfp(X1_base) != nu_fbase%nfp`.
3. Build `X1_fbase_nyq`, `X2_fbase_nyq` = `t_fBase(Xi_base%f%mn_max, mn_nyq, nfp, sin_cos_map(Xi_base%f%sin_cos), Xi_base%f%exclude_mn_zero)` (same Fourier space as X1/X2, on the nyq IP grid). If `.NOT.relambda`: also `LA_fbase_nyq` from LA_base%f, and `LA_s(LA_modes,nrho)`.

Per `irho` with `spos=rho_pos(irho)` (no clamp), `dPhids=phiPrime`, `iota`, `dChids=dPhids*iota`:
1. Radial interpolation: `X1_s = X1_base%s%evalDOF2D_s(spos, modes, 0, X1_in)`, `dX1ds_s = ...(DERIV_S)`; same for X2. If `.NOT.relambda`, `LA_s(:,irho) = LA_base%s%evalDOF2D_s(spos, LA_modes, 0, LA_in)`.
2. Evaluate on the IP grid with the nyq fbases: `X1_IP, dX1ds_IP, dX1dthet, dX1dzeta` and same for X2 (`evalDOF_IP(deriv, dofs)`; for `dX*ds_IP` the derivative flag is 0 applied to `dX*ds_s` DOFs).
3. Metrics (OMP loop over IP): `detJ = (dX1ds*dX2dthet - dX2ds*dX1dthet) * hmap%eval_Jh_aux(X1,X2,xv)`;
   `gam_tt = eval_gij_aux(dX1dthet,dX2dthet,0, X1,X2, dX1dthet,dX2dthet,0, xv)/detJ`;
   `gam_tz = eval_gij_aux(dX1dthet,dX2dthet,0, X1,X2, dX1dzeta,dX2dzeta,1, xv)/detJ`;
   `gam_zz = eval_gij_aux(dX1dzeta,dX2dzeta,1, X1,X2, dX1dzeta,dX2dzeta,1, xv)/detJ`. (Third arg of each tangent triple = hmap zeta component: 0 for theta, 1 for zeta.)
4. Lambda:
   - `relambda`: `Lambda_setup_and_solve(nu_fbase, dPhids, dChids, gam_tt, gam_tz, gam_zz, lambda(:,irho))` (3.3), then `LA_IP, dLAdthet_IP, dLAdzeta_IP = nu_fbase%evalDOF_IP(0/DERIV_THET/DERIV_ZETA, lambda(:,irho))`.
   - else: same evaluation with `LA_fbase_nyq` and `LA_s(:,irho)`. `lambda` is filled after the loop by `nu_fbase%change_base(LA_fbase_nyq, 2, LA_s, sf%lambda)` (projection of LA modes onto the nu_fbase modes; semantics of arg `2` must be read from fbase `change_base`).
5. Covariant B components (OMP loop, `REDUCTION(+:Itor,Ipol)`):
   `b_thet = dChids - dPhids*dLAdzeta`; `b_zeta = dPhids*(1 + dLAdthet)`;
   `Bcov_thet = gam_tt*b_thet + gam_tz*b_zeta`; `Bcov_zeta = gam_tz*b_thet + gam_zz*b_zeta`;
   `Itor = sum(Bcov_thet)/mn_IP`; `Ipol = sum(Bcov_zeta)/mn_IP` (division after the loop).
6. `stmp = 1/(Itor*iota + Ipol)`; `fm_IP = (Bcov_thet - Itor - Itor*dLAdthet)*stmp`.
7. `nu_m = projectIPtoDOF(.FALSE., 1.0, DERIV_THET, fm_IP)` (output zero-initialised by `nu_m=0` at setup; the routine writes whole vector, to confirm).
8. If `nu_fbase%mn_max(2) > 0` (3D): `fn_IP = (Bcov_zeta - Ipol - Itor*dLAdzeta)*stmp`; `nu_n = projectIPtoDOF(.FALSE., 1.0, DERIV_ZETA, fn_IP)`. If 2D, `nu_n` stays 0 (declared `nu_n=0` once before the loop; never modified in the 2D branch).
9. Per mode (m = `Xmn(1,i)`, n = `Xmn(2,i)`): `if m/=0: nu_m(i) *= dthet_dzeta*snorm_base(i)/m^2`; `if n/=0: nu_n(i) *= dthet_dzeta*snorm_base(i)/n^2`; `nu(i,irho) = (n==0) ? nu_m(i) : nu_n(i)`.
   Quirk: with the stale `nu_m`/`nu_n` arrays carried between surfaces, and the unscaled branch for m=0 or n=0 never used for the selected value, no leak occurs: for n==0 modes m must be nonzero (m=n=0 excluded). In 2D with n!=0 impossible (n max 0). Keep arrays zeroed per surface in C to be safe, results identical.
   Note the projection with a derivative flag yields `-m*<f, d_theta basis>`-type weights; the division by m^2 (and by n^2) together with the sign/`m` factor of the derivative gives nu_mn. The sign/Nfp conventions are inside `projectIPtoDOF`; port that function from the fbase design note and test it first.

### 3.3 `Lambda_setup_and_solve(fbase, phiPrime, chiPrime, gam_tt, gam_tz, gam_zz, LA_s)` (lambda_solve.F90 lines 165-255)
Let `M=fbase%modes`, `P=fbase%mn_IP`.
- `sAdiag(i) = 1/(max(1, m_i^2 + n_i^2) * P)` (real conversion; note `Xmn(2,:)` n is the integer mode times nothing else; no nfp factor).
- `gam_ta_da(:,i) = gam_tz*base_dthet_IP(:,i) - gam_tt*base_dzeta_IP(:,i)`; `gam_za_da(:,i) = gam_zz*base_dthet_IP(:,i) - gam_tz*base_dzeta_IP(:,i)` (P x M arrays).
- Amat column j: if `zero_odd_even(j) != MN_ZERO`: `Amat(:,j) = projectIPtoDOF(.FALSE., +phiPrime, DERIV_ZETA, gam_ta_da(:,j))`, then `projectIPtoDOF(.TRUE. (add), -phiPrime, DERIV_THET, gam_za_da(:,j))` accumulated into the same column; then `Amat(:,j) *= sAdiag(:)` (row scaling). Else (m=n=0) column = unit vector. For this fbase (`exclude_mn_zero=.TRUE.`) the unit-column branch never triggers.
- RHS(i) = `(chiPrime*sum(gam_ta_da(:,i)) + phiPrime*sum(gam_za_da(:,i)))*sAdiag(i)`, or 0 for MN_ZERO.
- Solve: `LA_s = SOLVE(Amat, RHS)` -> `linalg.F90`: copy of A, `DGETRF(n,n,Atmp,n,ipiv,info)`, then `DGETRS('N',n,nRHS=1,Atmp,n,ipiv,X,n,info)`, `X` initialised to RHS. Abort on nonzero info. No DPOSV/DGESV, no equilibration. C: `LAPACKE_dgetrf` / `dgetrs` (or Fortran-ABI `dgetrf_`/`dgetrs_`) on a column-major copy. Fortran `projectIPtoDOF` internals (BLAS) belong to the fbase port.
- Pivoted LU summation order differs between LAPACK implementations: match "up to rounding" needs a tolerance, not bit equality.

### 3.4 `find_boozer_angles(nrho, iota, fbase, LA_in, nu_in, tz_dim, tz_boozer, out)`
`bounds=(PI, PI/nfp)`. Per irho: `Gt = LA(:,irho) + iota(irho)*nu(:,irho)`; OMP loop over j: `out(:,j,irho) = get_booz_newton(x0=tz_boozer(:,j), bounds, fbase, Gt, nu(:,irho))`.
`get_booz_newton`: `NewtonRoot2D(1e-12, x0-bounds, x0+bounds, 0.1*bounds, x0, fobj)`; residual `FF = [x1 - x0_1 + base(x)·A, x2 - x0_2 + base(x)·B]` with `base = fbase%eval(0,x)` (single point, modes vector), `A=Gt`, `B=nu`; Jacobian `dFF = [[1+dbase_t·A, dbase_z·A],[dbase_t·B, 1+dbase_z·B]]` using `fbase%eval(DERIV_THET/DERIV_ZETA,x)`. The Newton solver (`MODgvec_Newton: NewtonRoot2D`) is not in scope files; it needs its own port or a note (section 8).
Optional check (`testlevel>0`): `evalDOF_xn(...)`, abort if max err > 1e-12.

### 3.5 `find_pest_angles(nrho, fbase, LA_in, tz_dim, tz_pest, out)`
Per irho, OMP loop over j: `out(1,j,irho) = get_pest_newton(theta_star, zeta, fbase, LA(:,irho))`, `out(2,j,irho)=zeta`.
`get_pest_newton`: `NewtonRoot1D_FdF(1e-12, theta*-PI, theta*+PI, 0.1*PI, theta*, theta*, fobj)`; `FRdFR(x) = [x + LA(x,zeta), 1 + dLA/dtheta(x,zeta)]` via `fbase%evalDOF_x((/x,zeta/), 0|DERIV_THET, LA)`. Root of `FR = theta*` (rhs argument passed as 6th arg). Note that for the state use (`find_pest_angles_2D`) `fbase = LA_base%f` (LA of the equilibrium, not recomputed).

### 3.6 `t_transform_sfl` (tools only)
- `transform_sfl_new`: `fac_nyq=4`, `mn_nyq_booz = 4*max(mn_max)+1` (both components, a scalar broadcast), `to_angle_method=1` hard coded, then `mn_nyq = 2*mn_max+1`. `booz_relambda` default `.TRUE.`. `sf%init()` creates X1sfl/X2sfl (and for Boozer GZ, GZsfl, a `t_sfl_boozer` with `rho_pos = clamp(sgrid_sfl%s_IP, 1e-4, 1-1e-12)`).
- `BuildTransform_SFL`: PEST method 1: `Gt_rho(:,irho) = LA_base%s%evalDOF2D_s(clamp(s_IP(irho)),...)`, then `find_pest_angles`, then `Transform_Angles_3d` for X1, X2. Boozer method 1: `booz%Get_Boozer`, `Gt = lambda + iota*nu`, `to_spline_with_BC(GZ_base, ...)` for `Gthet` and `GZ`, `booz%find_angles`, `Transform_Angles_3d` for X1, X2, Gthet (->Gtsfl), GZ (->GZsfl). Methods 2 (`Transform_Angles_sinterp`, projection with `__MATVEC_N` = DGEMV 'N' on `modes_IP(modes,mn_IP)`) is dead code with `to_angle_method=1`; skip unless needed.
- `Transform_Angles_3d`: per irho: radial eval of q_in at `s_IP`, `f%evalDOF_xn` at the root-searched angles, `q_m = f_out%initDOF(q_IP)` (interpolation). Then `to_spline_with_BC`: per mode `s%initDOF(q_m(mode,:))`, `BCtype_axis = -min(deg+1, m)`, BC value at axis = `q_m(mode,1)` for MN_ZERO/M_ZERO modes else 0, edge Dirichlet = `q_m(mode,nBase)`, via `s%applyBCtoDOF`. Requires sbase/sgrid port (see `design_sbase_sgrid.md`).

## 4. Parameters / defaults

| Name | Default | Source |
|---|---|---|
| `MNfactor` | 5 | `_sfl.py` |
| `M`, `N` | `MNfactor*M_max`, `MNfactor*N_max` | `_sfl.py` |
| `M_nyq`, `N_nyq` | `max(4M+1, M_nyq_LA)`, `max(4N+1, N_nyq_LA)` | `_sfl.py` |
| `sincos` | `"sin"` -> `" _sin_"` | `_sfl.py` |
| `recompute_lambda` / `relambda` | True | `_sfl.py`, `sfl_boozer_new` |
| rho range | `[1e-4, 1]` (Boozer), `[0,1]` (PEST) | `_sfl.py`, `sfl_boozer_new` (abort `InvalidParameterError`) |
| Newton tolerance | 1e-12 | both `get_*_newton` |
| Newton bracket | 2D: `x0 ± (PI, PI/nfp)`; 1D: `theta* ± PI` | |
| Newton max step | 0.1*bounds | |
| consistency check tolerance | 1e-12, only if `testlevel>0` | |
| `fac_nyq` | 4 (transform_sfl) | |
| `to_angle_method` | 1 | |
| `exclude_mn_zero` | `.TRUE.` for `nu_fbase` | `sfl_boozer_new` |

## 5. OpenMP regions and reductions

sfl_boozer.F90 (`SCHEDULE(STATIC)`, `DEFAULT(NONE)`):
1. Metrics loop over `i_mn=1..mn_IP`: private `i_mn, detJ`; writes `gam_tt/tz/zz(i_mn)`. No reduction. Calls `hmap` eval functions (must be thread-safe, pure).
2. B-covariant loop: private `i_mn, b_thet, b_zeta`; `REDUCTION(+:Itor,Ipol)`. Floating-point sum order depends on thread count, so results vary at the 1e-16 relative level. Matches "up to rounding"; in the C port use a deterministic reduction (per-thread partial sums combined in thread order) and document the thread-count dependence. For compare-to-reference tests, run Fortran and C with `OMP_NUM_THREADS=1`.
3. `fm_IP` loop and `fn_IP` loop: independent elementwise, no reduction.
4. `find_boozer_angles`: loop over `j` (per surface; irho loop is serial), private `j,x0`, firstprivate `irho,bounds`; Newton is independent per point.
5. The outer `irho` loop of `Get_Boozer_sinterp` is serial (shared `nu_m, nu_n`, `LA_IP`, ... work arrays).

transform_sfl.F90: `find_pest_angles` loop over `j` (as above, private `j, theta_star, zeta`); `to_spline_with_BC` loop over `iMode` (private `iMode, BCtype_axis, BCval_axis, BCval_edge`, `DEFAULT(SHARED)`); `Transform_Angles_sinterp` loop over `i_mn` (dead path).
lambda_solve.F90 (`Lambda_setup_and_solve`): loops over modes for `sAdiag`, `gam_ta_da/gam_za_da`, `Amat` columns (private `jMode`; `projectIPtoDOF` must be thread-safe, writes distinct `Amat(:,jMode)`), and RHS (private `iMode, sum_gam_*`; `SUM` over IP is serial inside each iteration, so deterministic). The LU solve is serial in this code (LAPACK may thread internally if the BLAS does).
pygvec/state.F90: `find_pest_angles_2D` has an OMP loop over `i_s` evaluating `evalDOF2D_s` per surface (private `i_s`, `DEFAULT(SHARED)`; independent writes to `LA(:,i_s)`).

## 6. C API

Proposed header `gvec_sfl.h` (double, 0-based indices at the C boundary; column-major arrays so they match the Fortran layout used in compare tools; document ordering).

```c
typedef enum { GVEC_SINCOS_SIN, GVEC_SINCOS_COS, GVEC_SINCOS_SINCOS } gvec_sincos_t;

typedef struct gvec_sfl_boozer {
  int  nrho;
  int  relambda;               /* default 1 */
  gvec_fbase *nu_fbase;        /* owned, exclude_mn_zero = 1 */
  double *rho_pos, *iota, *phiPrime;   /* [nrho] */
  double *lambda, *nu;         /* [modes * nrho], column-major: lambda[imode + modes*irho] */
  const gvec_hmap *hmap;       /* borrowed */
  void *hmap_xv;               /* owned, array of mn_IP aux variables */
} gvec_sfl_boozer;

gvec_sfl_boozer *gvec_sfl_boozer_new(const int mn_max[2], const int mn_nyq[2], int nfp,
    gvec_sincos_t sincos, const gvec_hmap *hmap, int nrho, const double *rho_pos,
    const double *iota, const double *phiPrime, int relambda);   /* aborts/returns NULL if rho outside [1e-4,1] */
void gvec_sfl_boozer_free(gvec_sfl_boozer *sf);

int  gvec_sfl_boozer_compute(gvec_sfl_boozer *sf,
    const gvec_base *X1b, const gvec_base *X2b, const gvec_base *LAb,
    const double *X1, const double *X2, const double *LA);       /* dofs (nbase, modes) column-major */

/* out(2, n, nrho) col-major; Newton failures reported by return code, per point status optional */
int gvec_sfl_boozer_find_angles(const gvec_sfl_boozer *sf, int n, const double *tz_boozer /*2*n*/, double *out);
int gvec_sfl_boozer_find_angles_irho(const gvec_sfl_boozer *sf, int irho /*0-based*/, int n,
    const double *tz_boozer, double *out /*2*n*/);
int gvec_sfl_boozer_eval_tz_all(const gvec_sfl_boozer *sf, int use_nu /*0:LA,1:NU*/, int n_s, const int *irho0,
    int n_tz, const double *thetazeta,
    double *Q, double *dQ_dthet, double *dQ_dzeta, double *dQ_dtt, double *dQ_dtz, double *dQ_dzz); /* each (n_s,n_tz) col-major */

int gvec_find_pest_angles(int nrho, const gvec_fbase *f, const double *LA /*modes*nrho*/,
    int n, const double *tz_pest, double *out /*2*n*nrho*/);
int gvec_find_pest_angles_state(const gvec_state *st, int n_s, const double *s, int n_tz, const double *tz_pest, double *out);

/* helper from lambda_solve */
int gvec_lambda_setup_and_solve(const gvec_fbase *f, double phiPrime, double chiPrime,
    const double *gam_tt, const double *gam_tz, const double *gam_zz, double *LA_s);
```

Dependencies: fbase (`eval`, `evalDOF_IP`, `evalDOF_xn`, `evalDOF_x`, `projectIPtoDOF`, `change_base`, `snorm_base`, `Xmn`, `x_IP`, `d_thet`, `d_zeta`, `base_dthet_IP`, `base_dzeta_IP`, `zero_odd_even`), sbase (`evalDOF2D_s` with `DERIV_S`), hmap (`eval_Jh_aux`, `eval_gij_aux`, `hmap_new_auxvar`), Newton 1D/2D, LAPACK (`dgetrf`, `dgetrs`), OpenMP optional.
`transform_sfl` functions (`gvec_transform_sfl_*`) deferred to a second phase.

## 7. Test plan

Reference: the Fortran executable/library built from `upstream` (via `tools/run_ref.sh`), compared with `tools/compare.py` (tolerance rtol ~1e-10 for Boozer DOFs, 1e-12 for PEST angles; to be tuned).
1. **fbase prerequisites**: `projectIPtoDOF` (with DERIV_THET/ZETA, `add` flag, scale), `snorm_base`, `change_base`, `evalDOF_xn` second derivatives. Dump Fortran values for a small (mn_max=(2,1)) and a larger (6,6) case, sin, cos, sincos.
2. **`Lambda_setup_and_solve` unit test**: random smooth positive-definite `gam_*` on the IP grid; compare `Amat` (instrument via debug dump in Fortran test driver), RHS, and `LA_s` (rtol 1e-10). Include a case with large m,n to exercise `sAdiag` scaling.
3. **Boozer on analytic equilibrium**: circular tokamak (2D, `N=0`, `nfp=1`): `lambda`, `nu` vs reference; check `nu ~ 0` for axisymmetric (n=0 branch only). Then a stellarator example (`ext_stellarator` config in the repo, W7-X-like nfp=5) with `relambda` true/false. Sweep `nrho` (1, 10), rho extremes (1e-4, 1.0).
4. **Integrability invariant** (self-check, no reference): with `relambda=1`, `nu_m` vs `nu_n` agree for m!=0, n!=0 modes (the commented-out debug in Fortran) to ~1e-10.
5. **`find_angles`**: round-trip: for random `(theta,zeta)`, compute `(theta_B, zeta_B)` from the Fourier series and check Newton recovers `(theta,zeta)`; compare with Fortran output for 1e4 points; check `maxerr<1e-12` as the Fortran `testlevel` check does. Include points near +-PI and for nfp>1 zeta in [0, 2PI/nfp].
6. **`evaluate_boozer_list_tz_all`**: finite-difference check of the 6 outputs; compare vs Fortran, for LA and NU, 0-based `rad` mapping.
7. **PEST**: `find_pest_angles` vs Fortran; round trip `theta* = theta + LA`; nrho=1 and many; Python-style 3D input loop.
8. **Threading**: run C with 1 and N threads; Itor/Ipol reduction differences below 1e-13 relative; Fortran at `OMP_NUM_THREADS=1` vs C 1 thread, rtol 1e-12.
9. **Error paths**: rho<1e-4, rho>1, nfp mismatch, singular `Amat` (DGETRF info != 0), Newton non-convergence.
10. **`transform_sfl` (phase 2)**: `X1sfl/X2sfl/Gtsfl/GZsfl` coefficients on the SFL spline vs Fortran tool output for PEST and Boozer.

## 8. Open questions

1. Design notes `design_fbase_base.md`, `design_sbase_sgrid.md`, `design_hmap.md` are missing in `gvec_c/docs`; their API names above are inferred from Fortran. Confirm C names.
2. `NewtonRoot2D` / `NewtonRoot1D_FdF` (`MODgvec_Newton`) are outside the given scope; their line-search/bracket/failure behavior determines output to 1e-12. Needs a design note (does it clamp to `[a,b]`, step damping, max iterations, abort on failure?).
3. `projectIPtoDOF(add, scale, deriv, f_IP, DOF)` semantics: does it overwrite or zero DOF when `add=.FALSE.`; sign convention for derivative bases; is `snorm_base` included? Needed to confirm step 3.2.7-9 and the Amat construction.
4. `change_base(LA_fbase_nyq, 2, LA_s, lambda)` (relambda false): meaning of arg `2` and treatment of modes absent in the target base.
5. `sfl_boozer_new` takes a `CHARACTER(8)` and the Python layer passes `" _sin_"` (with a leading space) and `"_sincos_"`, while the Fortran comment says `"_sin_cos_"`. Confirm that `sin_cos_map` / fbase init accepts these exact strings.
6. Kind mismatch: `init_boozer`/`find_pest_angles_2D` use default `REAL` (not `REAL(wp)`) and default `INTEGER` for `irho`. Verify the compile flags (`-fdefault-real-8`, `-fdefault-integer-8` vs int64 from Python) so C uses the right types.
7. `get_boozer_angles` on `rho=1.0` or surfaces where `Itor*iota+Ipol` is near zero: `stmp` has no guard. Keep, or add an error?
8. `spos` in `Get_Boozer_sinterp` is not clamped to `1-1e-12` (while `transform_sfl` clamps rho_pos before creating the object). Port without clamp (matches Fortran); confirm that rho=1 evaluation of splines is valid.
9. Whether `evaluate_sfl` named in the task refers to a function not in this pinned commit (not found in `_sfl.py`; grep of `python/gvec/core/compute.py` for sfl/boozer was not done per instructions).
10. `transform_sfl` is not used by the state API: confirm whether phase 1 of the C port must include it.
11. Reduction order: define the acceptable tolerance for Itor/Ipol when `OMP_NUM_THREADS>1`.
12. LAPACK provider for the C build (OpenBLAS/MKL/reference): affects the last bits of `DGETRF/DGETRS` results.
