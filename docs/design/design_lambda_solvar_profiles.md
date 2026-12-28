# Design note: lambda_solve, sol_var_MHD3D, mhd3d_vars, radial profiles

Upstream commit: see `gvec_c/upstream/COMMIT`. Sources (all under `upstream/src/`): `functionals/mhd3d/lambda_solve.F90` (LS), `functionals/mhd3d/sol_var_mhd3d.F90` (SV), `functionals/c_sol_var.F90`, `functionals/mhd3d/mhd3d_vars.F90` (MV), `profiles/c_rprofile.F90` (CP), `profiles/rprofile_polynomial.F90` (PP), `profiles/rprofile_bspline.F90` (PB).
Supporting sources read for exact semantics: `globals/linalg.F90` (SOLVE), `globals/globals.F90:385-424` (Eval1DPoly), `base/fbase.F90:1103-1237` (evalDOF_IP_tens, projectIPtoDOF_tens), `defines.FPP:220-236`, `functionals/mhd3d/mhd3d.F90:146-196, 615-705, 1158-1199`.
Cited notes: `design_sbase_sgrid.md` (s-basis, B-spline kernels), `design_fbase_base.md` (fbase), `design_hmap.md` (hmap aux calls).
`wp` = IEEE double. Radial variable `s` in the code is actually rho = sqrt(Phi/Phi_edge) (the sgrid coordinate); profiles are functions of rho^2.
Constants (`defines.FPP`, see design_fbase_base.md sec. 4): `DERIV_S=1`, `DERIV_THET=2`, `DERIV_ZETA=3`, `MN_ZERO=0`.

---------------------------------------------------------------------------------------------------

## 1. lambda_solve

### 1.1 Equation
Weak form of J^s = 0 on one flux surface: d/dzeta(B_theta) - d/dtheta(B_zeta) = 0, with B^theta = (iota - dlambda/dzeta)*Phi'/J, B^zeta = (1 + dlambda/dtheta)*Phi'/J. Only the surface-local `X1,X2` (and s-derivatives) are used, lambda is solved for its fourier modes `LA_s(1:modes)` at that s. The inputs `phiPrime_s = Phi'(rho)`, `chiPrime_s = chi'(rho)` are derivatives with respect to rho (see sec. 4.5). Callers: `mhd3d.F90:1196` (init of lambda, loop over `is=ns_str..ns_end`, `rhopos=MIN(1-1e-12,MAX(1e-4,s_IP(is)))`); no other caller in the minimizer.

### 1.2 `Lambda_solve(spos_in,hmap_in,hmap_xv,X1_base_in,X2_base_in,LA_fbase_in,X1_in,X2_in,LA_s,phiPrime_s,chiPrime_s)`
Order of operations:
1. `spos = MIN(1.0_wp-1.0e-12_wp, MAX(1.0e-04_wp, spos_in))`. (Both literals are `_wp`, so exact doubles. The caller already clamps the same way, the clamp is idempotent.)
2. `mn_IP = X1%f%mn_IP`; abort if `X2%f%mn_IP != mn_IP` or `LA%mn_IP != mn_IP` (messages `'X2 mn_IP /= X1 mn_IP'`, `'LA mn_IP /= X1 mn_IP'`).
3. Radial evaluation, per mode `iMode=1..X1%f%modes` (own OMP loop, then the same for X2):
   `X1_s(iMode)=X1%s%evalDOF_s(spos,0,X1_in(:,iMode))`, `X1_ds(iMode)=X1%s%evalDOF_s(spos,DERIV_S,X1_in(:,iMode))`. X2 identical. `evalDOF_s` is `eval` followed by `SUM(DOFs(j:j+deg)*base_x)` ascending, see design_sbase_sgrid.md sec. 4.10 (`eval_basis` for deriv 0, `eval_basis_and_n_derivs` for deriv 1; `j=base_offset(iElem)`).
4. Angular evaluation at the integration points (IP; all `mn_IP` points, theta fastest), via `fBase%evalDOF_IP` = `fBase_evalDOF_IP_tens` (`fbase.F90:83`, DGEMM tensor path, design_fbase_base.md):
   `X1_s_IP=evalDOF_IP(0,X1_s)`, `dX1ds=evalDOF_IP(0,X1_ds)`, `dX1dthet=evalDOF_IP(DERIV_THET,X1_s)`, `dX1dzeta=evalDOF_IP(DERIV_ZETA,X1_s)`; same for X2. Note: X1 and X2 use their own base `%f`, the derivative arrays dX1dthet etc. are all length `mn_IP`.
5. Jacobian, per IP (OMP loop):
   `detJ(i) = (dX1ds(i)*dX2dthet(i) - dX1dthet(i)*dX2ds(i)) * hmap%eval_Jh_aux(X1_s_IP(i),X2_s_IP(i),hmap_xv(i))`
   Evaluation order: the bracket is computed first (two products, one subtraction, no FMA assumed, see Q3), then the product with `J_h`.
6. `minJ=MINVAL(detJ)`; if `minJ < 1.0e-12` (this literal is a DEFAULT-REAL constant, i.e. single precision 1.0e-12 promoted to double = 9.99999997e-13 approx; reproduce as `(double)1.0e-12f`): `n_warnings_occured++`, print warning (min/max detJ, theta, zeta of MINLOC/MAXLOC, using `x_IP(1,i)`, `x_IP(2,i)`), no abort (the abort is commented out). No effect on results.
7. Metric over detJ, per IP (OMP loop), with `hmap%eval_gij_aux(qL1,qL2,qL3, q1,q2, qR1,qR2,qR3, xv)`:
   ```
   gam_tt(i) = gij_aux(dX1dthet,dX2dthet,0.0,  X1_s_IP,X2_s_IP,  dX1dthet,dX2dthet,0.0, xv(i)) / detJ(i)
   gam_tz(i) = gij_aux(dX1dthet,dX2dthet,0.0,  X1_s_IP,X2_s_IP,  dX1dzeta,dX2dzeta,1.0, xv(i)) / detJ(i)
   gam_zz(i) = gij_aux(dX1dzeta,dX2dzeta,1.0,  X1_s_IP,X2_s_IP,  dX1dzeta,dX2dzeta,1.0, xv(i)) / detJ(i)
   ```
   (gam = g_ab/detJ, a division, not a multiplication by a reciprocal.)
8. `Lambda_setup_and_solve(LA_fbase, phiPrime_s, chiPrime_s, gam_tt, gam_tz, gam_zz, LA_s)`.

### 1.3 `Lambda_setup_and_solve`
Let `M=LA%modes`, `N=mn_IP`. Local arrays: `Amat(M,M)`, `RHS(M)`, `sAdiag(M)`, `gam_ta_da(N,M)`, `gam_za_da(N,M)` (stack arrays in Fortran: size `N*M*8*2` bytes; use heap in C).

a) Diagonal preconditioner (OMP loop over iMode):
   `sAdiag(i) = 1.0_wp / ( MAX(1.0_wp, REAL(m*m + n*n, wp)) * REAL(mn_IP, wp) )`, with `m=Xmn(1,i)`, `n=Xmn(2,i)` INTEGER (n already includes nfp factor); the squares and the sum are integer arithmetic, converted once to double.
b) Per mode i (OMP loop), element-wise over IP index k=1..N:
   ```
   gam_ta_da(k,i) = gam_tz(k)*base_dthet_IP(k,i) - gam_tt(k)*base_dzeta_IP(k,i)
   gam_za_da(k,i) = gam_zz(k)*base_dthet_IP(k,i) - gam_tz(k)*base_dzeta_IP(k,i)
   ```
   (`base_dthet_IP`, `base_dzeta_IP`: `(mn_IP,modes)` arrays of the LA fbase, derivative of the basis functions with respect to theta / zeta.)
c) Matrix (OMP loop over column jMode=1..M). `zero_odd_even(j)` is `MN_ZERO` only for the m=n=0 cos mode, which is excluded in LA (`exclude_mn_zero=.TRUE.`, design_fbase_base.md sec. 3), so the `ELSE` branch (column = unit vector) is dead code but keep it:
   ```
   IF zero_odd_even(j) /= MN_ZERO:
     projectIPtoDOF(add=.FALSE., factor= PhiPrime_s, deriv=DERIV_ZETA, y_IP=gam_ta_da(:,j), DOFs=Amat(:,j))
     projectIPtoDOF(add=.TRUE. , factor=-PhiPrime_s, deriv=DERIV_THET, y_IP=gam_za_da(:,j), DOFs=Amat(:,j))
     Amat(:,j) = Amat(:,j)*sAdiag(:)
   ELSE: Amat(:,j)=0; Amat(j,j)=1
   ```
   Meaning: `Amat(i,j) = sAdiag(i) * [ PhiPrime * sum_k dzeta_i(k)*gam_ta_da(k,j)  +  (-PhiPrime) * sum_k dthet_i(k)*gam_za_da(k,j) ]`, row i = test mode, column j = trial mode. `projectIPtoDOF` = `fBase_projectIPtoDOF_tens` (`fbase.F90:85`), NOT the explicit DGEMV version (commented out). Its exact kernel (`fbase.F90:1169-1237`), with `nTotal=2*n_max+1`, `mTotal=mTotal1D`, `nyq1=mn_nyq(1)`, `nyq2=mn_nyq(2)`:
   - deriv=DERIV_ZETA: `Ctmp(nyq1, 2*nTotal) = y_IP(nyq1,nyq2) * base1D_dzeta_IPzeta(2*nTotal,nyq2)^T` (`__DGEMM_NT`, alpha=1, beta=0); then `Amn(mTotal,nTotal) = factor * base1D_IPthet(2*nyq1,mTotal)^T * Ctmp(2*nyq1,nTotal)` (`__ADGEMM_TN`, alpha=`factor`, beta=0).
   - deriv=DERIV_THET: Ctmp with `base1D_IPzeta`, then `Amn` with `base1D_dthet_IPthet`.
   - Copy back with `Amn(1+m (+offset), n/nfp)`: `add=.FALSE.` assigns, `add=.TRUE.` does `DOFs=DOFs+Amn` (so `factor` is applied inside the GEMM, and the sum `A_zeta + A_thet` is a separate add of two rounded results).
   Details in design_fbase_base.md sec. 4.12; reuse that C kernel (do not reimplement with the mode-wise sum, the rounding differs).
   Modes not representable in `Amn` (e.g. sin modes with m=0,n<=0) are not touched; for LA every mode index is copied (all `sin_range` and `cos_range` modes).
d) RHS (OMP loop over iMode, private `sum_gam_ta_da`, `sum_gam_za_da`):
   ```
   IF zero_odd_even(i) /= MN_ZERO:
     sum_gam_ta_da = SUM(gam_ta_da(:,i));  sum_gam_za_da = SUM(gam_za_da(:,i))   ! ascending k, start 0.0
     RHS(i) = (chiPrime_s*sum_gam_ta_da + phiPrime_s*sum_gam_za_da) * sAdiag(i)
   ELSE RHS(i)=0
   ```
   Note: the RHS sums over the IP of the derivative-of-basis expressions of mode i itself (i.e. it is the integral with test function = unit weight on the derivative, unlike `Amat`, which uses the projection). Port literally.
e) `LA_s = SOLVE(Amat,RHS)` (`linalg.F90:75-112`):
   ```
   Atmp=Amat; X=RHS; n=SIZE(A,1); nRHS=SIZE(RHS,1)/n (=1)
   DGETRF(n, n, Atmp, n, ipiv, info)          ! info/=0 -> abort 'Matrix is numerically singular!'
   DGETRS('N', n, nRHS, Atmp, n, ipiv, X, n, info)   ! info/=0 -> abort 'Matrix solve does not work!'
   ```
   `Amat` is column-major `Amat(i,j)` with leading dimension `n=M`. LAPACK is the one linked in the reference build (see Q1, results depend on its pivoting/blocking only at rounding level).

### 1.4 OpenMP
All regions are `PARALLEL DO SCHEDULE(STATIC)` over independent index writes: no reductions, no atomics, no shared accumulators. The sums (`SUM(gam_ta_da(:,i))`) are inside one iteration, hence serial per mode. Regions: X1 modes, X2 modes (evalDOF_s), `detJ`, `gam_*`, `sAdiag`, `gam_ta_da/gam_za_da`, Amat columns, RHS. Results are thread-count independent, except inside BLAS (DGEMM, DGETRF) which may use its own threading. In the C port the OMP regions can be reproduced as-is (`#pragma omp parallel for schedule(static)`), the results are bitwise independent of the thread count. `projectIPtoDOF` is called inside a parallel region, so the BLAS must be called single-threaded there (or be thread-safe).

---------------------------------------------------------------------------------------------------

## 2. sol_var type (`t_sol_var_MHD3D`, extends abstract `c_sol_var`)

### 2.1 Layout
`c_sol_var`: only `INTEGER :: nVars` plus 7 deferred procedures (`init, free, set_to_solvar, set_to_scalar, copy, norm_2, AXBY`, and a generic `set_to`). `t_sol_var_MHD3D` fields:
| Field | Type | Meaning |
|---|---|---|
| `initialized` | logical, default F | |
| `W_MHD3D` | real | functional value cache, `-1` at init, see 2.2 |
| `q(1:offset(3))` | real, allocated | single contiguous container |
| `X1(1:varsize(1,1),1:varsize(2,1))` | pointer into `q(1+offset(0):offset(1))` | `(X1_base%s%nBase, X1_base%f%modes)`, column major, radial index fastest |
| `X2(1:varsize(1,2),1:varsize(2,2))` | pointer into `q(1+offset(1):offset(2))` | same for X2 |
| `LA(1:varsize(1,3),1:varsize(2,3))` | pointer into `q(1+offset(2):offset(3))` | lambda |
| `varsize(2,3)` | int | `varsize(1,b)`=radial size, `varsize(2,b)`=modes of variable b |
| `offset(0:3)` | int | `offset(0)=0`, `offset(b)=offset(b-1)+varsize(1,b)*varsize(2,b)` |
Total length `offset(3) = nDOF_X1+nDOF_X2+nDOF_LA`. Storage order in `q`: X1 block, X2 block, LA block, each `X(is,iMode)` at `q[offset(b-1) + is-1 + (iMode-1)*nBase_b]`.

### 2.2 Operations
- `init(varsize(1:6))`: argument order `(nBase_X1, nBase_X2, nBase_LA, modes_X1, modes_X2, modes_LA)`. If already initialized: warning text `'WARNING: REALLOCATION OF SOL_VAR_MHD3D!!'`, `free`. Abort if `size(varsize)/=6` (message says "3 entries", wrong). `nvars=3`. After allocation: `W_MHD3D=-1`, `initialized=T`, then `set_to(0.0)` (which sets `q=0` and `W_MHD3D=0`). Then, only if `.NOT.test_called`, `sol_var_MHD3D_test` (needs `testlevel>0`; no effect on data, skip in C).
- `free`: no-op if not initialized. `nvars=-1`, deallocate, nullify, `W_MHD3D=-1`, `initialized=F`.
- `copy(tocopy)` (sf := tocopy): abort `'... not initialized sol_var from which to copy!'` if source not init; if `sf` initialized: warning + free; `init` with the sizes of `tocopy`, then `q(i)=tocopy%q(i)` for `i=1..offset(3)` (OMP static, pure copy), `W_MHD3D=tocopy%W_MHD3D`.
- `set_to_scalar(s)`: abort if not init; `q(i)=s` for all i; `W_MHD3D=0`.
- `set_to_solvar(toset [,scal_in])`: with `scal_in`: `q(i)=scal_in*toset%q(i)`, `W_MHD3D=0`. Without: `q(i)=toset%q(i)`, `W_MHD3D=toset%W_MHD3D`. No size check; loop length is `sf%offset(3)`.
- `norm_2()` -> `REAL(3)`: `norm_2(1)=SUM(X1*X1)`, `norm_2(2)=SUM(X2*X2)`, `norm_2(3)=SUM(LA*LA)`. It is the SQUARED norm, no sqrt, no normalization. Summation order: gfortran `SUM` over the whole 2D array, column-major element order (equivalent to flat loop `i=0..size-1`), accumulator initialised to 0.0, plain sequential adds (not OMP). Abort `'taking the norm of a sol_var that is not initialized'`. Each element square is rounded, then added (flag Q3 for FMA).
- `AXBY(aa,X,bb,Y)` (sf := aa*X + bb*Y): abort if X or Y not initialized; `q(i) = aa*X%q(i) + bb*Y%q(i)` for `i=1..sf%offset(3)`, OMP static. `W_MHD3D` is NOT updated (stale value kept!). `sf` may alias X or Y (elementwise, safe). Operation order: two products, one add (Q3: no FMA).
`W_MHD3D` is a cache that callers read after their own evaluation (not verified here, see design_mhd3d_evalfunc_*.md). Mirror the semantics exactly, do not "fix" the AXBY case.

---------------------------------------------------------------------------------------------------

## 3. mhd3d_vars (module `MODgvec_MHD3D_Vars`, all PUBLIC module state)

| Variable | Type / shape | Meaning |
|---|---|---|
| `X1_base, X2_base, LA_base` | `CLASS(t_base)`, allocatable target | radial (`%s`) x angular (`%f`) bases of X1, X2, lambda |
| `sgrid` | `t_sgrid` | the one radial grid |
| `nDOF_X1, nDOF_X2, nDOF_LA` | int | `sBase%nBase * fbase%modes` |
| `X1_BC_type(2,modes)`, `X2_BC_type`, `LA_BC_type` | int | BC type per mode (1=axis, 2=edge); see design_sbase_sgrid.md sec. 3 |
| `hmap`, `hmap_auxvar(:)` | `PP_T_HMAP`, `PP_T_HMAP_AUXVAR` allocatable | map h; aux vars per IP in zeta (design_hmap.md) |
| `which_init` | int | 0: parameters only, 1: VMEC |
| `which_hmap` | int | selected map id |
| `init_fromBCOnly`, `init_with_profile_pressure`, `init_with_profile_iota`, `init_average_axis`, `init_LA`, `boundary_perturb` | logical | init options (default F except `init_fromBCOnly=T`) |
| `boundary_perturb_type`, `BLEND_LEGACY=0`, `BLEND_COSM=1` (parameters), `boundary_perturb_depth`, `average_axis_move(2)`, `init_BC`, `getBoundaryFromFile` | int/real | init options (see design_mhd3d_init.md) |
| `PrecondType` | int | -1 off, 1 on |
| `MinimizerType, maxIter, outputIter, logIter, nlogScreen, minimize_tol, start_dt, dW_allowed, DoCheckDistance, DoCheckAxis` | scalar | minimizer controls |
| `Phi_edge` | real | toroidal flux at edge, input `PHIEDGE/TWOPI` (VMEC init: `Phi(nFluxVMEC)`), `mhd3d.F90:146-147, 183` |
| `mu_0, gamm, sgammM1` | real | permeability, adiabatic exponent, `1/(gamm-1)` |
| `X1_b(:), X2_b(:), LA_b(:)` | real | fourier modes of the edge boundary |
| `X1_a(:), X2_a(:)` | real | fourier modes of the axis |
| `X1pert_b(:), X2pert_b(:)` | real | boundary perturbation modes |
| `BFF` | `t_boundaryFromFile` | boundary read from file |
| `iota_profile, pres_profile, Phi_profile, chi_profile` | `CLASS(c_rProfile)` | see sec. 4 |
| free boundary: `Bext_squared(:)`, `FreeBoundary`, `Force_b_X1(:)`, `Force_b_X2(:)`, `Precond_b_X1(:)`, `Precond_b_X2(:)`, `precond_boundary`, `beta1`, `beta2`, `free_b_minimizer_type`, `free_b_minimizer`, `Fnorm_X{1,2}_b_{IP,modes}`, `epsilon_spectral`, `Q_spectral`, `spectral_width`, `xnorm_fb`, `gnorm_fb`, `mode_scale_X1(:)`, `mode_scale_X2(:)` | | out of the first port scope (free boundary); no module initial values (all uninitialized until set in `InitMHD3D`) |
No default initializers exist in the module (except the `BLEND_*` parameters); everything is set in `mhd3d.F90` init. In C: one `mhd3d_vars_t` struct, no globals needed if all functions take a pointer.

---------------------------------------------------------------------------------------------------

## 4. Profiles

### 4.1 Interface `c_rProfile` (CP)
Fields: `n_coefs`, `coefs(:)`. Deferred: `eval_at_rho2(rho2,deriv)` (n-th derivative with respect to rho2 = Phi/Phi_edge = rho^2; `deriv` optional, default 0) and `antiderivative()` (returns a new profile, antiderivative with respect to rho2 with value 0 at rho2=0). Concrete: `eval_at_rho(rho,deriv)` (derivative with respect to rho, deriv 0..4), `rProfile_drho2/3/4`.
All callers use `eval_at_rho`: `pres_profile%eval_at_rho(s)`, `Phi_profile%eval_at_rho(s,deriv=1)`, `chi_profile%eval_at_rho(s,deriv=1)`, `iota_profile%eval_at_rho(s[,deriv=1])` (`deriv=2` only for Phi in visu). The variable of the polynomial/spline is rho^2 (`rho2 = rho**2`).

### 4.2 Chain rule in `eval_at_rho` (exact formulae and operand order)
Helper `poly_derivative_prefactor(D,deriv)`: `p=1.0_wp; DO i=D-deriv+1,D: p=p*i` (real times integer, ascending i).
`g_k(rho) = rho2_derivative(rho,k)`: `k>2 -> 0.0`, else `poly_derivative_prefactor(2,k)*rho**(2-k)`. So `g0 = 1.0*rho**2` (`rho**2` is `rho*rho`), `g1 = 2.0*rho**1 = 2.0*rho`, `g2 = 2.0*rho**0 = 2.0`, `g3=g4=0`.
`f_k = sf%eval_at_rho2(rho2,deriv=k)` with `rho2=g0` (the same value, recomputed).
- k=0: `f0`
- k=1: `f1*g1`
- k=2: `g1**2 * f2 + g2 * f1`  (`g1**2 = g1*g1`; then `(g1**2)*f2`; then `+ g2*f1`)
- k=3: `3*g1*f2*g2 + g1**3*f3 + g3*f1` (evaluated left to right: `((3*g1)*f2)*g2`; `g1**3` is the gfortran expansion of x**3, see Q4; last term is `0*f1`, adds 0)
- k=4: `f4*g1**4 + 6*f3*g2*g1**2 + 3*f2*g2**2 + 4*f2*g3*g1 + f1*g4` (terms in this order, each product left to right, `3`,`4`,`6` integers converted to double)
- k>4: abort `"error in rprofile: derivatives higher than 4 with respect to rho=sqrt(phi/phi_edge) are not implemented!"`.

### 4.3 Polynomial profile (PP, `t_rProfile_poly`)
- Variable: rho2 (= Phi/Phi_edge, `spos^2`). Coefficients `coefs(1:n)` ascending powers: `p(x)=coefs(1) + coefs(2)*x + ... + coefs(n)*x^(n-1)`, `deg=n-1`. Input `<var>_coefs` times `<var>_scale` (each coefficient multiplied by the scale before the constructor, `mhd3d.F90:641-642`).
- Constructor dummy `REAL :: coefs(:)` is default real (see Q2).
- `eval_at_rho2(x,deriv)`:
  - `deriv>deg` -> 0.0.
  - `deriv==0`: Horner, `v=0.; DO i=n,1,-1: v=v*x+coefs(i)` (`Eval1DPoly`, `globals.F90:385`).
  - `deriv==1`: `v=0.; DO i=n,2,-1: v=v*x+REAL(i-1,wp)*coefs(i)` (`Eval1DPoly_deriv`). Note `REAL(i-1)*coefs(i)` product first, then `v*x + (that)`.
  - `deriv>=2`: `v=0; DO d=deg+1,deriv+1,-1: pf=poly_derivative_prefactor(d-1,deriv); v=v*x+pf*coefs(d)`.
- `antiderivative`: `coefs_new(1:n+1)`, `coefs_new(1)=0`, `coefs_new(i+1)=coefs(i)/REAL(i,wp)`.
- Used for `Phi_profile = poly({0, Phi_edge})` i.e. `Phi=Phi_edge*rho^2`; `Phi'(rho)=Phi_edge*1.0*g1 = Phi_edge*(2*rho)`: computed as `f1*g1` with `f1 = EVAL1DPOLY_deriv(2,{0,Phi_edge},x)` = `0*x + REAL(1)*Phi_edge` = `Phi_edge` (loop i=2 only: `0.*x+1.0*Phi_edge`).

### 4.4 B-spline profile (PB, `t_rProfile_bspl`)
- Variable: rho2 in [0,1] (first knot must be 0, last 1: checked in `InitProfile`, abort `"First/Last knot position must be =0/=1 for bspline of <var> profile!"`).
- Constructor `t_rProfile_bspl(knots,coefs)` (positional order is `(knots,coefs)`; keyword call `(coefs=...,knots=...)` also used):
  `deg = COUNT(ABS(knots-knots(1)) <= 1E-12) - 1`; abort `"The Bspline knot sequence need the same multiplicity at the beginning and end (=degree+1)."` if `COUNT(ABS(knots-knots(n_knots)) <= 1E-12) != deg+1`; abort `"Number of Bspline coeffcients must be number of knots - (degree+1)!"` if `n_coefs != n_knots-deg-1`. Note `1E-12` is a default-real literal (single precision, promoted).
  If `deg>0`: `sll_s_bsplines_new(bspl, deg, periodic=.FALSE., xmin=knots(1), xmax=knots(n_knots), ncells=SIZE(knots(deg+1:n_knots-deg))-1, breaks=knots(deg+1:n_knots-deg))`, i.e. the breakpoints are the knots without the `deg` repeated copies at each end, so the library builds the standard clamped knot vector (design_sbase_sgrid.md sec. 4.4: `knots(1-deg:npoints+deg)` with end knots repeated). For `deg==0`, `bspl` is not allocated (eval would crash, Q5).
- `eval_at_rho2(x,deriv)`: `IF deriv<=deg`: `CALL bspl%eval_basis_and_n_derivs(x,deriv,base_eval(0:deriv,:),jmin)` then `v = SUM(coefs(jmin:jmin+deg)*base_eval(deriv,:))` (ascending j=0..deg, accumulator 0.0); else `v=0.0`. IMPORTANT: always uses `eval_basis_and_n_derivs`, also for deriv=0 (the value row of that routine, inverse-knot-difference variant, not `eval_basis`, see design_sbase_sgrid.md sec. 4.5, last paragraph). Local array `base_eval(0:deg,0:deg)`, `derivs(k,j)`: k derivative order, j the local basis index, `jmin` the 1-based global index of the first non-zero basis function. Evaluation point `x` at the upper end 1.0: `find_cell` returns the last cell.
- `antiderivative` (de Boor p.128): `n_coefs'=n_coefs+1`, `n_knots'=n_knots+2`, `deg'=deg+1`; `knots'(2:n_knots'-1)=knots`, `knots'(1)=knots(1)`, `knots'(n_knots')=knots(n_knots)`; `coefs'(1)=0`, loop `i=1..n_coefs`: `intermid = coefs(i)*(knots(i+deg')-knots(i))/deg'` (deg' as integer converted: `(coefs*diff)/deg'`, left to right), `coefs'(i+1)=coefs'(i)+intermid`. (Indices `knots(i+deg')` refer to the ORIGINAL knots, `i+deg+1<=n_knots`.) Result is a new `t_rProfile_bspl(knots',coefs')`.
- Memory: `FINAL` frees `bspl`, `knots`, `coefs`.

### 4.5 Which profiles exist
Defined in `InitMHD3D` (`mhd3d.F90:146-196`), all in rho2:
| Profile | Source | Content |
|---|---|---|
| `iota_profile` | `InitProfile(sf,"iota",.)` from parameter file (`iota_type` = `polynomial`, `bspline`, or `interpolation`), or `vmec_iota_profile` (B-spline from VMEC `iotaf` via cubic interpolation at rho^2) when VMEC init and `init_with_profile_iota=F` | iota(rho2), scaled by `iota_scale` |
| `pres_profile` | same, `"pres"`, `pres_scale`; VMEC: `vmec_pres_profile` | pressure (mu0-free units as input) |
| `Phi_profile` | `t_rProfile_poly((/0,Phi_edge/))` (root only) | `Phi = Phi_edge*rho2` |
| `chi_profile` | `iota_profile%antiderivative()` then `chi%coefs = chi%coefs*Phi_edge` (elementwise product) | `chi = Phi_edge * int_0^rho2 iota d(rho2)` |
`InitProfile` types: `polynomial` (`<var>_coefs` ascending in rho2, each `*scale`), `bspline` (`<var>_coefs`, `<var>_knots`, scale on coefs), `interpolation` (`<var>_vals`, `<var>_rho2`, `_BC_type_axis/_edge` in {`not_a_knot`,`1st_deriv`,`2nd_deriv`} matched by `INDEX`, optional `_BC_vals`; calls `interpolate_cubic_spline(rho2,vals,coefs,knots,BC[,BC_val])` from `base/cubic_spline.F90`, out of scope here; then B-spline with `coefs*scale`). Pygvec path (`pygvec/state.F90:408-413`) sets `iota_profile=iota_fobj`, `chi=antiderivative*Phi_edge` the same way.
`phiPrime = Phi_edge*2*rho` is dPhi/drho; `iota = chi'/Phi'` holds with both rho derivatives.
No `eval_at_rho` of `pres` beyond deriv 1; `iota` deriv 1 and Phi deriv 2 appear only in visualization.

---------------------------------------------------------------------------------------------------

## 5. Porting notes and C API

Rules: keep the Fortran operand order, no `-ffast-math`, no `-ffp-contract=fast` (use `-ffp-contract=off`, matching the reference gfortran build when FMA is not emitted, see Q3). Column-major everywhere for `Amat`, `X1/X2/LA` and the GEMM calls.

```c
/* sol_var */
typedef struct {
  int nvars;               /* 3 */
  int varsize[2][3];       /* [0][b] radial, [1][b] modes */
  int offset[4];
  double W_MHD3D;
  double *q;               /* length offset[3] */
  double *X1, *X2, *LA;    /* = q+offset[0..2], column major (nBase,modes) */
  int initialized;
} sol_var_t;
void   sol_var_init(sol_var_t*, const int varsize[6]);   /* (nB_X1,nB_X2,nB_LA, m_X1,m_X2,m_LA), q=0, W=0 after set_to(0) */
void   sol_var_free(sol_var_t*);
void   sol_var_copy(sol_var_t *sf, const sol_var_t *src);        /* frees sf first if initialised */
void   sol_var_set_to_scalar(sol_var_t*, double s);              /* W=0 */
void   sol_var_set_to_solvar(sol_var_t*, const sol_var_t *src, const double *scal /*NULL=none*/); /* W = scal? 0 : src->W */
void   sol_var_norm2(const sol_var_t*, double out[3]);           /* sequential sums, squared norms */
void   sol_var_axby(sol_var_t*, double a, const sol_var_t*, double b, const sol_var_t*); /* W untouched */

/* profiles */
typedef struct rprofile rprofile_t;   /* vtable: eval_rho2, antiderivative, free */
rprofile_t *rprofile_poly_new(int n, const double *coefs);
rprofile_t *rprofile_bspl_new(int n_knots, const double *knots, int n_coefs, const double *coefs);
double      rprofile_eval_rho2(const rprofile_t*, double rho2, int deriv);
double      rprofile_eval_rho (const rprofile_t*, double rho,  int deriv);   /* deriv 0..4 */
rprofile_t *rprofile_antiderivative(const rprofile_t*);
void        rprofile_scale_coefs(rprofile_t*, double f);                     /* chi%coefs*Phi_edge */
void        rprofile_free(rprofile_t*);

/* lambda */
void lambda_solve(double spos_in, const hmap_t*, const hmap_auxvar_t *xv /*[mn_IP]*/,
                  const base_t *X1b, const base_t *X2b, const fbase_t *LAf,
                  const double *X1 /*(nB,modes)*/, const double *X2, double *LA_s /*[LAf->modes]*/,
                  double phiPrime, double chiPrime);
```
Re-use: `sbase_eval_dof_s` and `fbase_eval_dof_ip`, `fbase_project_ip_to_dof` from the base-layer ports (design_sbase_sgrid.md, design_fbase_base.md), `hmap->eval_Jh_aux`, `eval_gij_aux` (design_hmap.md), and `bspl_eval_basis_and_n_derivs` (design_sbase_sgrid.md sec. 6 API). The profile B-spline needs its own `bspl_t` built from `knots[deg..n_knots-deg-1]` as breakpoints, exactly the same constructor as the s-basis.
Error handling: abort with the same text as the Fortran messages.
Test routines (`sol_var_MHD3D_test`) are not ported (data-neutral, `testlevel>0` only).

---------------------------------------------------------------------------------------------------

## 6. Dump points (for `tools/compare.py`)

| # | Where | Quantity | Shape |
|---|---|---|---|
| L1 | `lambda_solve` after step 3 | `X1_s, X1_ds, X2_s, X2_ds` | `(modes)` each |
| L2 | after step 4 | `X1_s_IP, dX1ds, dX1dthet, dX1dzeta`, X2 same | `(mn_IP)` |
| L3 | after step 5 | `detJ` | `(mn_IP)` |
| L4 | after step 7 | `gam_tt, gam_tz, gam_zz` | `(mn_IP)` |
| L5 | in `setup_and_solve` after (a),(b) | `sAdiag`, `gam_ta_da`, `gam_za_da` | `(M)`, `(mn_IP,M)` x2 |
| L6 | after (c) | `Amat` (before DGETRF) | `(M,M)` |
| L7 | after (d) | `RHS` | `(M)` |
| L8 | after (e) | `LA_s` | `(M)` |
| P1 | `eval_at_rho` return | for fixed rho set {1e-4, 0.1, 0.5, 0.9, 1-1e-12}, deriv 0..4, iota/pres/Phi/chi | scalars |
| P2 | after `antiderivative` | `coefs`, `knots` of chi | `(n_coefs+1)`, `(n_knots+2)` |
| S1 | after `AXBY` / `norm_2` | `q` (checksum), `norm_2(3)` | |

---------------------------------------------------------------------------------------------------

## 7. Open questions

- Q1. Which LAPACK/BLAS does the reference build link, and is it threaded? DGETRF/DGETRS/DGEMM results differ at rounding level between implementations; a bitwise match is only possible with the same library.
- Q2. `polyProfile_new` has dummy `REAL, INTENT(IN) :: coefs(:)` (default kind). With `wp=double` this only compiles with `-fdefault-real-8` or if `REAL` is promoted by the build. No `fdefault-real` flag was found in `upstream` CMake files; need the real compile flags. If default real stays single, the polynomial coefficients would be rounded to float. Also the default-real literals `1.0e-12`, `1E-12` (LS step 6, PB constructor) depend on this flag.
- Q3. FMA contraction and vectorization of the loops in LS (`detJ`, `gam_ta_da`, `RHS`, `SUM`) in the reference build (`-O?`, `-march=native`, `-ffast-math`?). Needed to decide whether C must use `fma()` or `-ffp-contract=off` and whether `SUM` is vectorized (changes summation order).
- Q4. `g1**3`, `g1**4`, `g2**2`, `rho**2` integer powers: gfortran expands to multiplication chains (`x*x*x` as `(x*x)*x`, `x**4` as `(x*x)*(x*x)`), to be verified against the assembly or a test value.
- Q5. B-spline profile with `deg==0` leaves `bspl` unallocated: `eval_at_rho2` for `deriv<=0` would dereference it. Is a piecewise-constant profile ever used? Also knots with interior multiplicity >1 are accepted by the constructor but break the non-uniform spline library assumption (simple breakpoints).
- Q6. `fBase_projectIPtoDOF_tens` result `Amn` for modes outside the `(m,n)` index set: confirm in `design_fbase_base.md` sec. 4.12 that LA has no unrepresented modes (assumed: `sin_range`/`cos_range` cover all LA modes).
- Q7. `norm_2` and `AXBY` loops are over `sf%offset(3)` while `X`,`Y` may have different sizes: no check upstream, port without check but assert in debug builds.
- Q8. The RHS uses `SUM(gam_ta_da(:,i))` (test function absent), while the matrix projects with the test-mode derivatives; verified against the source text only (comment in source: `1/J( iota (g_thet,zeta dsigma_dthet - ...`). If the compare tool shows an offset in `LA_s`, re-check against the VMEC `lambda` convention.
