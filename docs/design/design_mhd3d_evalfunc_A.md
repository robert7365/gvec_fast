# design_mhd3d_evalfunc_A: EvalAux / EvalEnergy / EvalForce

Source: `upstream/src/functionals/mhd3d/mhd3d_evalfunc.F90` (abbrev. **EF**), `mhd3d_vars.F90` (**VARS**), `mhd3d.F90` (**M3**), `base/base.F90` (**BASE**), `base/fbase.F90` (**FB**), `base/sbase.F90` (**SB**), `defines.FPP` (**DEF**). Line numbers refer to the pinned upstream. Preconditioner (BuildPrecond/ApplyPrecond) is covered in `design_mhd3d_evalfunc_B.md`. See `design_sbase_sgrid.md`, `design_fbase_base.md`, `design_hmap.md` for the called base/hmap routines.

Notation: `nGP`=total radial Gauss points = `nElems*(degGP+1)`; `mn_IP`=`mn_nyq(1)*mn_nyq(2)` angular integration points (theta fastest, then zeta; FB `x_IP`); `modes`=#Fourier modes of the variable; `nBase`=radial spline DOFs; `deg`,`degGP`=spline degree, Gauss points per element-1. `dthet_dzeta = d_thet*d_zeta` (EF:138). Single MPI rank assumed below (`nGP_str=1,nGP_end=nGP`, `nElems_str=1,nElems_end=nElems`, `modes_str=1,modes_end=modes`); the C port can drop all MPI.

## 1. Public routines in scope and their callers

| Routine | EF lines | Purpose | Callers |
|---|---|---|---|
| `InitializeMHD3D_evalFunc()` | 109-201 | cache grid sizes, allocate module arrays | `M3:492` (end of `InitMHD3D`) |
| `InitProfilesGP()` | 207-237 | evaluate `pres, chi', Phi', Phi'^2` at the radial Gauss points (MPIroot, then Bcast) | `M3:781` (before first EvalEnergy in `InitSolution`/`MHD3D run`), `gvec_post.F90:92` |
| `EvalAux(dofs,JacCheck)` | 245-419 | all integration-point quantities, Jacobian check | `EvalEnergy`, `EvalForce`, `EvalTotals`, `mhd3d_minimize.F90:216`, (`callEvalAux=.FALSE.` paths rely on previous call) |
| `EvalTotals(dofs,vol,surfAvg)` | 426-467 | `vol`, `surfAvg` (helper, listed for completeness) | `restart.F90:105` |
| `EvalEnergy(dofs,callEvalAux,JacCheck)` (function) | 474-547 | `W_MHD3D` | `mhd3d_minimize.F90:217,491`, `M3:784,1410`, `gvec_post.F90:93` |
| `EvalForce(dofs,callEvalAux,JacCheck,F,noBC)` | 554-1045 | force `F = -dW/du` projected on basis, BC + preconditioner applied | `mhd3d_minimize.F90:219,532`, `M3:809,1390`, `gvec_post.F90:94` |
| `ApplyBC_Fstrong(whichVar,F)` | 1052-1099 | strong BC on the force DOFs (only when `PrecondType<=0`) | `EvalForce:898,949,1009` |
| `EvalBoundaryForce(dofs,F_b_X1,F_b_X2)` | 1565-1635 | free-boundary extra force at `s=1` (MPIroot, only `FreeBoundary`) | `EvalForce:871` |
| `BuildPrecond`, `ApplyPrecond` | 1111-1551 | NOT in scope. `EvalForce` calls `BuildPrecond()` at EF:605 (if `PrecondType>0`) and `ApplyPrecond` at 890,941,993 | -- |

Call pattern in the minimizer (`mhd3d_minimize.F90:216-219`, `:490-532`): `EvalEnergy(u_trial,.TRUE.,JacCheck=2)` first (calls EvalAux); if accepted, `EvalForce(u_trial,.FALSE.,...)` re-uses the aux arrays. Both therefore assume the module state belongs to the same `dofs`. C port: make the aux state an explicit object and carry a "valid for this dofs" flag.

Defaults that matter (M3:109-128): `PrecondType=1`, `FreeBoundary=F`, `fac_nyq=4`, `mu_0=2e-7*TWOPI`, `gamm=0.0` (fixed) so **`sgammM1 = 1/(0-1) = -1`**.

## 2. Module arrays

All `(mn_IP, nGP_str:nGP_end)` REAL(wp), Fortran column-major, `i_mn` fastest (EF:30-71 declared, 117-130 allocated with `mold=J_h`). 38 arrays x `mn_IP*nGP*8` bytes.

| Group | Arrays | Meaning |
|---|---|---|
| fields | `X1_IP_GP, X2_IP_GP` | X1, X2 |
| derivs | `dX1_ds,dX2_ds, dX1_dthet,dX2_dthet,dLA_dthet, dX1_dzeta,dX2_dzeta,dLA_dzeta` | partial derivatives |
| Jacobians | `J_h, J_p, sJ_h, sJ_p, detJ, sdetJ` | `J_h` from hmap; `J_p=dX1_ds*dX2_dthet-dX2_ds*dX1_dthet`; `detJ=J_p*J_h`; `s*`=reciprocals |
| field b | `b_thet, b_zeta` | normalized contravariant B: `b^theta=chi'-Phi'*dLA_dzeta`, `b^zeta=Phi'*(1+dLA_dthet)` |
| covariant | `sJ_bcov_thet, sJ_bcov_zeta, bbcov_sJ` | `b_alpha/detJ`, and `b^a g_ab b^b/detJ` |
| metric (hmap) | `g_tt,g_tz,g_zz` | `g_{thet,thet}`, `g_{thet,zeta}`, `g_{zeta,zeta}` (of the (theta,zeta)-derivative vectors) |
| hmap derivs | `g_t1,g_t2,g_z1,g_z2` | `dq^i_dthet G^{i1}` etc (`G_ij` hmap metric) |
| | `Jh_dq1,Jh_dq2,gtt_dq1,gtt_dq2,gtz_dq1,gtz_dq2,gzz_dq1,gzz_dq2` | `d/dq1`, `d/dq2` of `J_h,g_tt,g_tz,g_zz` |
| | `Gh11,Gh22` | hmap `G_11,G_22`; **not used in EvalAux/Force**, only by BuildPrecond |

1D, size `nGP`: `pres_GP, chiPrime_GP, phiPrime_GP, phiPrime2_GP` (EF:25-28; set by `InitProfilesGP`, EF:224-228: `chiPrime_GP=chi_profile%eval_at_rho(s,deriv=1)`, `pres_GP=pres_profile%eval_at_rho(s)`, `PhiPrime_GP=Phi_profile%eval_at_rho(s,deriv=1)`, `PhiPrime2_GP=PhiPrime_GP**2`). `w_GP(nGP)`, `s_GP(nGP)` (private) copied from `X1_base%s` (EF:131-133); `zeta_IP(mn_IP)=X1_base%f%x_IP(2,:)`.
Scalars: `nGP,mn_IP,nElems,degGP,dthet_dzeta`.
Free boundary only (EF:78-84, allocated 142-145; size `mn_IP`): `X1_boundary, X2_boundary, dX1_dthet_boundary, dX2_dthet_boundary, X1_prefactor_spec_cond, X2_prefactor_spec_cond`.

`EvalForce` automatic (stack!) arrays (EF:575-585): `F_X1_GP_IP, F_X1ds_GP_IP (nGP,modes_X1)`, `F_X2_GP_IP, F_X2ds_GP_IP (nGP,modes_X2)`, `F_LA_GP_IP (nGP,modes_LA)`, `dW, btt_sJ, btz_sJ, bzz_sJ, coefY, coefY_thet, coefY_zeta, coefY_s (mn_IP,nGP)`, `F_b_X1, F_b_X2`. Allocate on heap in C.

Memory: persistent `38*8*mn_IP*nGP` bytes; EvalForce temporaries `8*8*mn_IP*nGP + 5*8*nGP*modes`. Example `mn_IP=2000, nGP=100*3...` scale linearly in `mn_IP*nGP`; `mn_IP ~ O(modes)` with prefactor set by `fac_nyq` (default 4; `design_fbase_base.md` for exact `mn_nyq`), so aux memory grows as `nGP*modes`.

Preconditioner arrays (`D_buf`, `DX1_*`, `precond_*`, EF:87-105, 147-197): out of scope.

## 3. EvalAux (EF:245-419)

Inputs: `dofs%X1(nBase,modes_X1)`, `%X2`, `%LA`. All loops over `iGP` outer, `i_mn` inner (`i_mn` contiguous).

| Step | EF | Operation | Result |
|---|---|---|---|
| 0 | 267-271 | abort if `JacCheck<=-1` | |
| 1 | 279-282 | `X1_base%evalDOF_all(X1, y=X1_IP_GP, dy_dthet=dX1_dthet, dy_dzeta=dX1_dzeta)` (BASE:273-350): s-stage `y_tmp(iGP,mode)=MATMUL(base_GP(0:degGP,0:deg,iElem), X1(j:j+deg,mode))` once, then per iGP three `fbase%evalDOF_IP(0/DERIV_THET/DERIV_ZETA, y_tmp(iGP,:))` (dense DGEMV, section 7) | `X1_IP_GP, dX1_dthet, dX1_dzeta` |
| 2 | 283 | `X1_base%evalDOF((/DERIV_S,0/),X1,dX1_ds)` (BASE:187-260): s-stage with `base_ds_GP`, f-stage `evalDOF_IP(0,..)` | `dX1_ds` |
| 3 | 287-291 | same for X2 | `X2_IP_GP,dX2_dthet,dX2_dzeta,dX2_ds` |
| 4 | 292-299 | if `FreeBoundary`: `X1_boundary=X1_base%f%evalDOF_IP(0, X1(nBase,:))`, `dX1_dthet_boundary=...(DERIV_THET, X1(nBase,:))`, same for X2 | boundary arrays (s=1 DOFs; last spline coef is interpolatory) |
| 5 | 302-309 | `hmap%eval_all((/mn_nyq(1),mn_nyq(2),nGP/), dim_zeta=2, hmap_auxvar, X1_IP_GP,X2_IP_GP,dX1_dthet,dX2_dthet,dX1_dzeta,dX2_dzeta, J_h,g_tt,g_tz,g_zz, Jh_dq1,gtt_dq1,gtz_dq1,gzz_dq1, Jh_dq2,gtt_dq2,gtz_dq2,gzz_dq2, g_t1,g_t2,g_z1,g_z2,Gh11,Gh22)` (2D arrays passed as 3D, `i_mn = i_theta + mn_nyq(1)*(i_zeta-1)`, `xv(j)` selected by zeta index; `design_hmap.md`) | metric arrays |
| 6 | 312-330 | loop 1 (below) | `J_p, detJ, min/max` |
| 7 | 332-379 | Jacobian check (below) | `JacCheck` |
| 8 | 390-392 | `LA_base%evalDOF_all(LA, dy_dthet=dLA_dthet, dy_dzeta=dLA_dzeta)` (only if JacCheck OK) | `dLA_dthet,dLA_dzeta` |
| 9 | 396-414 | loop 2 (below) | b, sJ_*, bbcov_sJ |

**Loop 1** (EF:319-328), per `(i_mn,iGP)`:
```
J_p   = dX1_ds*dX2_dthet - dX2_ds*dX1_dthet           ! (a*b) - (c*d)
detJ  = J_p*J_h
min_detJ=MIN(min_detJ,detJ); max_detJ=MAX(max_detJ,detJ)   ! init +HUGE/-HUGE
```
**Jacobian check** (EF:333-379): `max_abs=MAX(|min|,|max|)`. If `min_detJ < 1e-12*max_abs`: `JacError=-3` if `max_detJ < -1e-12*max_abs`; else `-2` if `MIN(|min|,|max|) <= 1e-12*max_abs`; else `-1`. If `JacError/=0`: `JacCheck==1` -> warning print + abort with the message of the error; `JacCheck==2` -> `JacCheck=JacError` (quiet). **If no error: `JacCheck=1` unconditionally** (EF:377, also when it was 2 on input). If `JacCheck<=-1` after this: return before LA is evaluated and before loop 2, so b/sJ arrays are stale. Callers react (`EvalEnergy` returns `W=1e30`, `EvalForce` aborts).
`min_abs_detJ,max_abs_detJ` declared; only `max_abs_detJ` used.

**Loop 2** (EF:401-413), per `(i_mn,iGP)`, in this order:
```
b_thet = chiPrime_GP(iGP) - phiPrime_GP(iGP)*dLA_dzeta
b_zeta = phiPrime_GP(iGP)*(1.0 + dLA_dthet)
sJ_p   = 1.0/J_p ;  sJ_h = 1.0/J_h ;  sdetJ = sJ_p*sJ_h        ! NOT 1/detJ
sJ_bcov_thet = (g_tt*b_thet + g_tz*b_zeta)*sdetJ
sJ_bcov_zeta = (g_tz*b_thet + g_zz*b_zeta)*sdetJ
bbcov_sJ     =  b_thet*sJ_bcov_thet + b_zeta*sJ_bcov_zeta
```
Match the exact expression forms (`sdetJ = (1/J_p)*(1/J_h)`, not `1/(J_p*J_h)`), these differ in the last bit.

Operation counts per point: loop 1 ~ 5 flops, loop 2 ~ 22 flops plus 2 divides.

## 4. EvalEnergy (EF:474-547)

```
W_MHD3D = dthet_dzeta * ( 0.5 * Wmag + mu_0*sgammM1 * Wpres )
Wmag    = sum_iGP w_GP(iGP) * Wmag_GP(iGP),       Wmag_GP  = sum_i_mn bbcov_sJ(i_mn,iGP)
Wpres   = sum_iGP w_GP(iGP) * pres_GP(iGP) * Vprime_GP,  Vprime_GP = sum_i_mn detJ(i_mn,iGP)
```
Per-point `bbcov_sJ = b^a g_ab b^b/detJ`, so `0.5*Wmag*dthet_dzeta = int |B~|^2 detJ/2 ds dth dz` with `B~` the field normalized without mu_0 (`B^2 = bbcov_sJ/detJ`). Pressure term: `mu_0*p/(gamma-1)*detJ` with `gamma=0` => `-mu_0*int p detJ`. So `W = mu_0 * W_physical` (consistent with `dW = 0.5 B~^2 + mu_0 p` in EvalForce).

Exact evaluation order (EF:523-537):
```
Wmag=0; Wpres=0
for iGP (OMP, STATIC, reduction(+:Wmag,Wpres)):
   Wmag_GP=0;  for i_mn=1..mn_IP: Wmag_GP += bbcov_sJ(i_mn,iGP)      ! !$OMP SIMD reduction(+:Wmag_GP)
   Vprime_GP=0; for i_mn=1..mn_IP: Vprime_GP += detJ(i_mn,iGP)       ! !$OMP SIMD reduction
   Wmag  = Wmag  + Wmag_GP*w_GP(iGP)
   Wpres = Wpres + Vprime_GP*pres_GP(iGP)*w_GP(iGP)     ! (Vprime*pres)*w
W = dthet_dzeta*( (0.5*Wmag) + (mu_0*sgammM1)*Wpres )    ! mu_0*sgammM1*Wpres = (mu_0*sgammM1)*Wpres
par_AllReduce(W,'SUM')      ! single rank: no-op
```
Early return: if `callEvalAux` and EvalAux gives `JacCheck<=-1` then `W=1e30` (EF:505). If `callEvalAux=.FALSE.` and `JacCheck<=-1` abort. The SIMD reductions let the compiler split the sums into vector lanes (order is compiler/flag dependent; see section 6).

## 5. EvalForce (EF:554-1045)

Output `F%X1(nBase,modes_X1), F%X2, F%LA`, all zeroed per mode before accumulation (EF:688,777,829). Force = `-dW/du` projected on the test function `Y_j(theta,zeta)*B_k(s)`.

### 5.0 Prelude
EF:595-601: `IF(callEvalAux) EvalAux`; abort if `JacCheck<=-1`. EF:605: `IF(PrecondType>0) BuildPrecond()` (uses aux arrays, B-note).

### 5.1 Common pointwise arrays (EF:612-623), loop `iGP`,`i_mn`
```
p_mu_0 = mu_0*pres_GP(iGP)
dW     = 0.5*bbcov_sJ*sdetJ + p_mu_0          ! (0.5*bbcov_sJ)*sdetJ + p_mu_0  = |B~|^2/2 + mu_0 p
btt_sJ = 0.5*b_thet*b_thet*sdetJ              ! ((0.5*b_thet)*b_thet)*sdetJ
btz_sJ = 0.5*b_thet*b_zeta*sdetJ
bzz_sJ = 0.5*b_zeta*b_zeta*sdetJ
```
### 5.2 X1 force integrands (EF:640-668), per point
```
coefY     = ( dW*J_p*Jh_dq1 - btt_sJ*gtt_dq1 - bzz_sJ*gzz_dq1 - btz_sJ*2.0*gtz_dq1 )
coefY_thet= ( -dW*J_h*dX2_ds + 2.0*( -btt_sJ*g_t1 - btz_sJ*g_z1 ) )
coefY_zeta= ( 2.0*( -bzz_sJ*g_z1 - btz_sJ*g_t1 ) )
coefY_s   = dW*J_h*dX2_dthet
```
(Fortran: `-a*b*c` is `-((a*b)*c)`, products left to right, sums left to right. `-btt*g_t1 - btz*g_z1` = `(-(btt*g_t1)) - (btz*g_z1)`.) Weak form (comment EF:643-652): the full integrand is `coefY*Y + coefY_thet*dY/dtheta + coefY_zeta*dY/dzeta + coefY_s*Y*(dB_k/ds)` where `Y` is the Fourier basis function of mode j and the first three terms are multiplied with `B_k(s)`, the last with `B_k'(s)`.

**X2** integrands (EF:≈716-757), same structure with `dq2` data:
```
coefY     = ( dW*J_p*Jh_dq2 - btt_sJ*gtt_dq2 - bzz_sJ*gzz_dq2 - btz_sJ*2.0*gtz_dq2 )
coefY_thet= (  dW*J_h*dX1_ds + 2.0*( -btt_sJ*g_t2 - btz_sJ*g_z2 ) )
coefY_zeta= ( 2.0*( -bzz_sJ*g_z2 - btz_sJ*g_t2 ) )
coefY_s   = -dW*J_h*dX1_dthet
```
**LA**: no coefY arrays. Weak form uses `sJ_bcov_thet`, `sJ_bcov_zeta` directly (EF:815-823):
`F_LA(k,j) = sum_gp Phi'(gp)*w_gp*dthet_dzeta * sum_ip [ sJ_bcov_thet*dY_j/dzeta - sJ_bcov_zeta*dY_j/dtheta ] * B_k(s_gp)`.

### 5.3 Projection onto Fourier modes (per iGP, OMP over iGP; EF:674-681 for X1, 766-771 X2, 820-822 LA)
`projectIPtoDOF(add, factor, deriv, y_IP, DOFs)` (FB:1034-1062): `DOFs = (add?1:0)*DOFs + factor * base_deriv_IP^T * y_IP` (single DGEMV 'T', section 7). `w_GP_IP = w_GP(iGP)*dthet_dzeta` (X1,X2); LA uses `PhiPrime_GP(iGP)*w_GP(iGP)*dthet_dzeta`.

Order of calls (matters for rounding: first call initializes with beta=0, next ones accumulate with beta=1):

| Var | call 1 (add=F) | call 2 (add=T) | call 3 (add=T) | call 4 (add=F) |
|---|---|---|---|---|
| X1 | `F_X1_GP_IP(iGP,:) = w*B_IP^T coefY` | `+= w*B_dthet_IP^T coefY_thet` | `+= w*B_dzeta_IP^T coefY_zeta` | `F_X1ds_GP_IP(iGP,:) = w*B_IP^T coefY_s` |
| X2 | same with X2 base | same | same | `F_X2ds_GP_IP` |
| LA | `F_LA_GP_IP(iGP,:) = (+w)*B_dzeta_IP^T sJ_bcov_thet` (deriv=DERIV_ZETA) | `+= (-w)*B_dthet_IP^T sJ_bcov_zeta` (deriv=DERIV_THET) | -- | -- |

`F_*_GP_IP(iGP,:)` is a row of an `(nGP,modes)` array (stride `nGP`, copy-in/copy-out temporary for BLAS in practice). Use contiguous `(modes,nGP)` row or `(nGP,modes)` consistently; no arithmetic effect.

### 5.4 Radial assembly with sbase (single rank; X1: EF:684-697, X2 773-786, LA 827-838)
```
for iMode (OMP): F(:,iMode)=0
   for iElem=1..nElems (ascending):
      iGP   = (iElem-1)*(degGP+1)+1 ;  iBase = base_offset(iElem)
      F(iBase:iBase+deg,iMode) = F(iBase:iBase+deg,iMode)
           + MATMUL( F_GP(iGP:iGP+degGP,iMode),   base_GP(0:degGP,0:deg,iElem) )     ! row-vector x matrix, sum over q=0..degGP
           + MATMUL( Fds_GP(iGP:iGP+degGP,iMode), base_ds_GP(0:degGP,0:deg,iElem) )   ! X1, X2 only
```
Evaluation is `(F + M1) + M2` left to right; per entry `M1(b)=sum_{q=0..degGP} F_GP(iGP+q)*base_GP(q,b,iElem)` (ascending `q`; implementation of gfortran `MATMUL` is flag dependent, see Open questions). Adjacent elements overlap in `deg` entries, accumulated in ascending element order. LA has no `ds` term.

### 5.5 Rank reduction (skip in C)
`par_IReduce` per mode block to owner rank (EF:706-711, 795-800, 846-851), then `par_Wait`; later `par_Bcast`/`par_IBcast` of final result (EF:903-907, 954-958, 1017-1021). No-ops with 1 rank.

### 5.6 Free boundary (EF:871-875, only `MPIroot.AND.FreeBoundary`; X1 done before any BC)
```
EvalBoundaryForce(dofs, F_b_X1, F_b_X2)
Force_b_X1 = F%X1(nBase,:) + F_b_X1 ;  Force_b_X2 = F%X2(nBase,:) + F_b_X2      ! module VARS vars, used by boundary minimizer M3:1392
```
(taken after the interior force assembly but *before* `applyBCtoRHS` and preconditioner; for X2 the `nBase`-row is read before the X2 BC is applied: EF:872-874, the X2 reduce was already waited? see Open questions Q6.)
`EvalBoundaryForce` (EF:1565-1635), with `q=1, p=Q_spectral-q` (`Q_spectral` default 5, `epsilon_spectral` default 0.001, M3:525-526):
```
m = Xmn(1,:) (integer);   dofs at s=1: X1b=X1(nBase,:), X2b=X2(nBase,:)
num = sum_{m/=0} m**(q+p) * X1b**2  (X1 loop first, then X2 loop adds)  ;  den = sum_{m/=0} m**p * X1b**2  (+X2 terms)
spectral_width(M) = num/den                      ! module var, diagnostic
X1_prefactor = m**p*(m**q - M) ; X2_prefactor = same with X2 m
X1_condensed = evalDOF_IP(0, X1_prefactor*X1b) ; X2_condensed = evalDOF_IP(0, X2_prefactor*X2b)
I_spectral   = X1_condensed*dX1_dthet_boundary + X2_condensed*dX2_dthet_boundary
epsilon_m    = epsilon_spectral/den
J_h_boundary(i_mn) = hmap%eval_Jh((X1_boundary(i_mn), X2_boundary(i_mn), zeta_IP(i_mn)))   ! pointwise hmap
coefY = -0.5*Bext_squared*J_h_boundary*dX2_dthet_boundary - epsilon_m*dX1_dthet_boundary*I_spectral
F_b_X1 = projectIPtoDOF(add=F, factor=dthet_dzeta, deriv=0, coefY)
coefY =  0.5*Bext_squared*J_h_boundary*dX1_dthet_boundary - epsilon_m*dX2_dthet_boundary*I_spectral
F_b_X2 = projectIPtoDOF(add=F, factor=dthet_dzeta, deriv=0, coefY)
```
Also sets `Fnorm_X1_b_IP=SUM(coefY**2)` etc. (diagnostics, `SUM` plain ascending). Note `0.5` and the exponent expressions are default-REAL / INTEGER literals (`0.5` is exactly representable, so no issue). `m**p` with `p=4` integer power.

### 5.7 BC / axis handling and preconditioning (after reduction)

Per variable V in (X1, X2, LA), in this order (EF:877-1011): `X1` block, `X2` block, `LA` block.
1. `V_base%s%applyBCtoRHS(F%V(:,iMode), V_BC_type(:,iMode))` for all modes (OMP over modes; SB:1362-1405).
2. `IF PrecondType>0`: `ApplyPrecond(nBase, precond_V(iMode), F%V(:,iMode))` -> banded solve (B-note). Else (`PrecondType<=0`): X1,X2: `ApplyBC_Fstrong(1|2,F)`; LA: first `LA_base%s%mass%solve_inplace(1, F%LA(:,iMode))` (EF:1002), then `ApplyBC_Fstrong(3,F)`.
3. (MPI Bcast).
`noBC` (optional): the only use is a `RETURN` at the very end of the routine (EF:1036-1041), so it has no effect on the result.

`applyBCtoRHS(RHS,BC)` (SB:1362-1405), `r(0:deg)`:
* axis `tBCaxis=BC(1)`: `OPEN` nothing; `DIRICHLET` -> `RHS(1)=0`; else (`NEUMANN,SYMM,SYMMZERO,ANTISYMM`, and m-dependent negative codes `-m`) -> `r=RHS(1:deg+1); RHS(1:deg+1)=MATMUL(R_axis(1:deg+1,1:deg+1,tBCaxis), r)`.
* edge `tBCedge=BC(2)`: `OPEN` nothing; `DIRICHLET` -> `RHS(nB)=0`; else `r=RHS(nB-deg:nB); RHS(nB-deg:nB)=MATMUL(R_edge(nB-deg:nB,nB-deg:nB,tBCedge), r)`.
Axis done first, then edge.

BC types set in `M3:313-365`: `X1,X2`: edge `DIRICHLET`; axis `X1X2_BCtype_axis(zero_odd_even(iMode))`, or for code 0 the m-dependent `-MIN(deg+1, m)`; `LA`: edge `OPEN`, axis `LA_BCtype_axis(zero_odd_even)` (same m-dependent rule). The axis regularity ("m-dependent" behaviour at s=0) lives entirely in `R_axis` (sbase init, SB:600-700) and in the precond; no explicit axis term in the force integrands.

`ApplyBC_Fstrong(whichVar,F)` (EF:1052-1099): `BC_val=(0,0)`; for each mode `X1_base%s%applyBCtoDOF(F%X1(:,iMode), X1_BC_type(:,iMode), BC_val)` (X2, LA analog). `applyBCtoDOF` is bound to `sBase_applyBCtoDOF_LGM` (SB:228,1310-1355): axis/edge `DIRICHLET` -> `DOFs(1 | nB)=BC_val`; other types -> `r=DOFs(1:deg+1); r=MATMUL(R_axis(:,:,t),r); DOFs(1:deg+1)=SOLVE(AR_axis(:,:,t),r)` (edge same with `R_edge,AR_edge`). `SOLVE` from `MODgvec_linalg` (LAPACK, see section 7). Only active when `PrecondType<=0`.

### 5.8 Accumulation order summary
* iGP (radial Gauss) and `i_mn` loops are independent for the pointwise arrays.
* Angular sum: inside DGEMV 'T' over `i_mn=1..mn_IP` (BLAS-dependent partial-sum order).
* Radial sum: first `+=` over the 3 (X1,X2) or 2 (LA) `projectIPtoDOF` calls (beta=1 DGEMV: `y = 1*y + alpha*A^T x`), then over `q` in `MATMUL`, then over elements in ascending order. The `GP` quadrature weight sits in the DGEMV `alpha` (so `w*dthet_dzeta` is multiplied *inside* BLAS, after the dot product).

## 6. OpenMP regions

All `!$OMP PARALLEL DO SCHEDULE(STATIC)`; list in EvalAux/Energy/Force:

| EF lines | Region | Split over | Reduction | Result depends on thread count? |
|---|---|---|---|---|
| 313-330 | EvalAux loop 1 | `iGP` | `MIN(min_detJ)`, `MAX(max_detJ)` | No (exact) |
| 397-414 | EvalAux loop 2 | `iGP` | none | No |
| 454-460 | EvalTotals | `iGP` | `+vol, +surfAvg` | **Yes** (rounding of sum partitioning) |
| 519-538 | EvalEnergy | `iGP` | `+Wmag, +Wpres`; inner `!$OMP SIMD REDUCTION(+:Wmag_GP)`, `(+:Vprime_GP)` | **Yes** (thread partials combined in unspecified order; also SIMD lanes) |
| 611-624 | EvalForce prepare | `iGP` | none | No |
| 634-669 | coefs X1 / 716-757 coefs X2 | `iGP` | none | No |
| 672-682, 764-772, 818-824 | fbase projection | `iGP` (`w_GP_IP` private) | none; each iGP writes its own row `F_*_GP_IP(iGP,:)` | No (each thread calls serial DGEMV; but a threaded BLAS inside would be nested) |
| 685-698, 774-787, 828-839 | sbase assembly | `iMode` | none; each thread owns column `iMode`; element loop serial | No |
| 878-883, 928-934, 980-986 | `applyBCtoRHS` | `iMode` | none | No |
| 887-893, 938-944, 990-996 | ApplyPrecond | `iMode` | none | No |
| 999-1005 | LA mass solve (PrecondType<=0) | `iMode` | none | No |
| `ApplyBC_Fstrong` 1070-1097 | | `iMode` | none | No |
| BASE:305-340 (evalDOF_all), hmap `eval_all` | | `iMode` / `iGP` / pointwise | none | No |

Only `EvalEnergy` (and `EvalTotals`) have thread-count dependent rounding. Reference runs for comparison should use `OMP_NUM_THREADS=1`, and the C port should sum sequentially with the order `i_mn` ascending in the inner sum, `iGP` ascending outer. SIMD reduction lanes make even the 1-thread Fortran result flag dependent (`-O2` vs `-O3 -march=native`); then compare `W` to relative `~1e-14`, not bitwise.

## 7. External calls

BLAS (via DEF:144-161 macros; `__PADGEMV(NT,fy,y,fMat,sz1,sz2,Mat,Vec) = DGEMV(NT,sz1,sz2,fMat,Mat,sz1,Vec,1,fy,y,1)`):

| Where | Call | Args |
|---|---|---|
| `fbase%evalDOF_IP(deriv=0/2/3, DOFs)` (FB:1000-1021), used in EvalAux/BASE | `DGEMV('N', M=mn_IP, N=modes, alpha=1, A=base_IP | base_dthet_IP | base_dzeta_IP, lda=mn_IP, x=DOFs(modes) [or y_tmp(iGP,:) copy], 1, beta=0, y=y_IP, 1)` | via `__MATVEC_N` |
| `fbase%projectIPtoDOF(add,factor,deriv,y_IP,DOFs)` (FB:1034-1062), EvalForce, EvalBoundaryForce | `DGEMV('T', M=mn_IP, N=modes, alpha=factor, A=base_(IP|dthet_IP|dzeta_IP), lda=mn_IP, x=y_IP, 1, beta=radd(0 or 1), y=DOFs, 1)` | `__PAMATVEC_T` |

Calls per iGP: EvalAux: X1: 3 (value,thet,zeta) + 1 (ds) = 4 DGEMV 'N'; X2: 4; LA: 2 => **10**. EvalForce: X1: 4, X2: 4, LA: 2 DGEMV 'T' => **10**. All matrices are the dense precomputed `(mn_IP,modes)` tables (not the tensor-product `_tens` routines). Free boundary adds 4+2 `evalDOF_IP` in EvalAux, 2 `evalDOF_IP` and 2 `projectIPtoDOF` in EvalBoundaryForce.

Intrinsic `MATMUL` (not BLAS unless `-fexternal-blas`): BASE:222-250,305-312 (s-stage `base_GP(0:degGP,0:deg,iElem) x DOFs(j:j+deg)`, `(degGP+1)x(deg+1)` times vector), EF:694-695,783-784,834-835 (row vector times matrix), SB:1372-1404 (R_axis/R_edge, `(deg+1)x(deg+1)` times vector).
LAPACK (not verified in detail, check `MODgvec_linalg` and the SLL banded matrix): `applyBCtoDOF_LGM` calls `SOLVE(A,b)` (small dense `(deg+1)` system); the preconditioner solve and the LA mass solve (`LA_base%s%mass%solve_inplace(1,vec)`) use the banded spline matrix `sll_t_spline_matrix_banded`. See B-note and `design_sbase_sgrid.md`.

sbase/fbase/hmap references (arrays named as in call):
* `X?_base%s%base_GP(0:degGP,0:deg,1:nElems)`, `%base_ds_GP`, `%base_offset(iElem)`, `%grid%nElems_str/end`, `%nBase,%deg,%degGP`, `%nGP, %s_GP, %w_GP` (see `design_sbase_sgrid.md`).
* `X?_base%f%base_IP, base_dthet_IP, base_dzeta_IP (mn_IP,modes)`, `%x_IP(2,mn_IP)`, `%mn_nyq(2)`, `%d_thet,%d_zeta`, `%Xmn(2,modes)`, `%zero_odd_even`, `%modes` (see `design_fbase_base.md`).
* `hmap%eval_all(...)`, `hmap%eval_Jh(qloc(3))` (EF:1620) (see `design_hmap.md`).
* profiles: `chi_profile%eval_at_rho(s,deriv=1)`, `pres_profile%eval_at_rho(s)`, `Phi_profile%eval_at_rho(s,deriv=1)` (called at EF:224-227; implemented in `design_mhd3d_init.md` territory).

## 8. Operation counts and GPU kernels

Let `G=nGP`, `P=mn_IP`, `M1,M2,ML` = modes of X1,X2,LA, `d=deg`, `q=degGP+1`.

| Phase | Flops (leading) | Memory traffic | Notes |
|---|---|---|---|
| EvalAux s-stage | `2*q*(d+1)*nElems*(M1*2+M2*2+ML)` = `2*G*(d+1)*(2M1+2M2+ML)` | small | per-element dense small matvec |
| EvalAux f-stage | `2*P*M*G` x 10 DGEMV (`4*M1... `: `2PG*(4M1+4M2+2ML)`) | reads `3 base tables (P,M)` per variable, writes `10 PG` | **dominant**, GEMM-shaped (matrix `(P,M)` times `(M,G)` batch) |
| EvalAux pointwise | hmap `eval_all` ~100-300 flops/pt (hmap dependent) + ~30 flops/pt | writes 38 arrays x PG | memory-bound, embarrassingly parallel |
| EvalEnergy | `2PG` adds, `2G` mults | reads `bbcov_sJ, detJ` | reduction |
| EvalForce pointwise | ~`2*(25+25)+20` ~ 120 flops/pt | reads ~25 arrays, writes 8 | embarrassingly parallel |
| EvalForce f-stage | `2PG*(4M1+4M2+2ML)` | same tables as above | **dominant**, GEMM `(M,P)x(P,G)` batch with 3-4 RHS sets |
| EvalForce s-stage | `2*G*(d+1)*(2M1+2M2+ML)` | | per-element small matvec + scatter-add |
| BC/precond | `O(modes*(deg+1)^2)` BC, `O(modes*nBase*deg)` banded solve | | small |

Scaling: with `P ~ c*M` (`mn_nyq` from `fac_nyq`), cost ~ `G*M^2` for EvalAux and EvalForce each; memory `~38*P*G*8` bytes.

Candidate GPU kernels (after the exact-order CPU version matches):
1. `f_eval`: batched `Y(P,G)=B(P,M)*Ytmp(M,G)` for 10 combos. One DGEMM per (variable, derivative) (batched over `G`), matrices constant.
2. `aux_pointwise`: loop1 + loop2 (+ hmap eval_all fused), per-point, writes ~38 arrays; or recompute instead of store.
3. `jac_minmax_reduce`: min/max reduction (exact, order independent).
4. `energy_reduce`: sum of `bbcov_sJ` and `detJ` over `P` per iGP then over `G` (needs deterministic tree to be thread-count independent).
5. `force_coef`: 5.1+5.2 pointwise (fuse with `f_proj`).
6. `f_proj`: batched `F_GP(G,M) = base^T (M,P) * coef(P,G)` x 4/4/2 (transposed GEMM). Accumulation of 3 terms into the same output can be a single GEMM with stacked K dimension (changes rounding vs the Fortran 3 successive DGEMV).
7. `s_assemble`: per `(iMode,iElem)` small `q x (d+1)` matvec, scatter-add into overlapping `deg`-wide windows (atomic or element-colouring: even/odd elements, to keep ascending-element accumulation order).

## 9. Porting notes and suggested C API

Porting rules (exact math):
1. Keep column-major, `i_mn` fastest, array `x[i_mn + mn_IP*(iGP-nGP_str)]`. 1-based -> 0-based: `iGP`, `iElem`, `base_offset`, `iBase` shift by 1.
2. Keep all expression forms literal (no algebraic simplification, e.g. `0.5*bbcov_sJ*sdetJ + p_mu_0`, `sdetJ=(1/J_p)*(1/J_h)`); compile with `-ffp-contract=off` for bitwise comparison to the Fortran build (check upstream flags, Q1).
3. Use DGEMV (`'N'` and `'T'`) with the same M,N,lda, alpha, beta as in section 7. Start with the dense `(mn_IP,modes)` tables; do not replace by tensor GEMM until verified.
4. Preserve the add=F then add=T,T order of `projectIPtoDOF` (beta 0,1,1) and the `(F+M1)+M2` order of the sbase assembly.
5. `JacCheck` semantic: on success returns 1 (even if input 2); negative error code only if input 2; abort (return error) if input 1.
6. `callEvalAux=false` assumes aux arrays are current for the same `dofs`; keep a validity token.
7. Free boundary: implement last; `Bext_squared` array comes from `M3:528` (user/boundary code).
8. `noBC` has no effect.
9. Allocate the `EvalForce` temporaries on the heap, not the stack.
10. Single-rank: drop `par_*`, `req1..3`.

Suggested C API (opaque structs; `sbase_t, fbase_t, base_t, hmap_t, profile_t` as in the other design notes):
```c
typedef struct { int nGP, mn_IP; double dthet_dzeta; double *w_GP, *s_GP, *zeta_IP;
                 double *pres_GP, *chiPrime_GP, *phiPrime_GP, *phiPrime2_GP;
                 double *J_h,*J_p,*sJ_h,*sJ_p,*detJ,*sdetJ,*X1_IP_GP,*X2_IP_GP,*dX1_ds,*dX2_ds,
                        *dX1_dthet,*dX2_dthet,*dLA_dthet,*dX1_dzeta,*dX2_dzeta,*dLA_dzeta,
                        *b_thet,*b_zeta,*sJ_bcov_thet,*sJ_bcov_zeta,*bbcov_sJ,
                        *g_tt,*g_tz,*g_zz,*g_t1,*g_t2,*g_z1,*g_z2,
                        *Jh_dq1,*Jh_dq2,*gtt_dq1,*gtt_dq2,*gtz_dq1,*gtz_dq2,*gzz_dq1,*gzz_dq2,*Gh11,*Gh22;
                 double *X1_boundary,*X2_boundary,*dX1_dthet_boundary,*dX2_dthet_boundary; /* FreeBoundary */
                 int aux_valid; } evalfunc_t;
typedef struct { double *X1,*X2,*LA; /* (nBase, modes) column-major */ } solvar_t;

int  evalfunc_init(evalfunc_t*, const base_t *X1,const base_t *X2,const base_t *LA, int free_boundary);
void evalfunc_init_profiles_gp(evalfunc_t*, const profile_t *pres,*chi,*Phi);
void evalfunc_free(evalfunc_t*);
int  evalfunc_eval_aux(evalfunc_t*, const evalfunc_ctx_t*, const solvar_t *u, int *jac_check);
double evalfunc_energy(evalfunc_t*, const evalfunc_ctx_t*, const solvar_t *u, int call_aux, int *jac_check);
int  evalfunc_force(evalfunc_t*, const evalfunc_ctx_t*, const solvar_t *u, int call_aux, int *jac_check, solvar_t *F);
int  evalfunc_apply_bc_fstrong(const evalfunc_ctx_t*, int which_var, solvar_t *F);
void evalfunc_eval_boundary_force(...);   /* later */
/* ctx: bases X1,X2,LA, hmap, hmap_auxvar, mu_0, sgammM1, PrecondType, BC_type arrays, Bext_squared, epsilon_spectral, Q_spectral */
```
Unit-testing helper: expose pointer getters for every aux array so dumps can be compared 1:1.

## 10. Dump points

Dump with `file:line, routine, variable, shape` (insert `WRITE`/binary dump just before the stated line; single rank, `OMP_NUM_THREADS=1`).

| # | file:line (insert before) | routine | variable | shape |
|---|---|---|---|---|
| D1 | EF:279 | EvalAux | `dofs_in%X1, %X2, %LA` (input) | `(nBase,modes_X1)`, `(nBase,modes_X2)`, `(nBase,modes_LA)` |
| D2 | EF:292 | EvalAux | `X1_IP_GP,dX1_dthet,dX1_dzeta,dX1_ds,X2_IP_GP,dX2_dthet,dX2_dzeta,dX2_ds` | `(mn_IP,nGP)` each |
| D3 | EF:312 (after hmap eval) | EvalAux | `J_h,g_tt,g_tz,g_zz,Jh_dq1,Jh_dq2,gtt_dq1,gtt_dq2,gtz_dq1,gtz_dq2,gzz_dq1,gzz_dq2,g_t1,g_t2,g_z1,g_z2,Gh11,Gh22` | `(mn_IP,nGP)` |
| D4 | EF:331 (after loop 1) | EvalAux | `J_p, detJ`, scalars `min_detJ,max_detJ, JacError, JacCheck` | `(mn_IP,nGP)`, scalar |
| D5 | EF:393 | EvalAux | `dLA_dthet,dLA_dzeta` | `(mn_IP,nGP)` |
| D6 | EF:415 (end of EvalAux) | EvalAux | `b_thet,b_zeta,sJ_p,sJ_h,sdetJ,sJ_bcov_thet,sJ_bcov_zeta,bbcov_sJ` | `(mn_IP,nGP)` |
| D7 | EF:225 (InitProfilesGP end, 237) | InitProfilesGP | `pres_GP,chiPrime_GP,phiPrime_GP,phiPrime2_GP` | `(nGP)` |
| D8 | EF:535 (inside loop) | EvalEnergy | `Wmag_GP(iGP), Vprime_GP(iGP)` per iGP (1D array dump) | `(nGP)` each |
| D9 | EF:539-543 | EvalEnergy | `Wmag, Wpres, W_MHD3D` | scalar |
| D10 | EF:625 (after prepare loop) | EvalForce | `dW,btt_sJ,btz_sJ,bzz_sJ` | `(mn_IP,nGP)` |
| D11 | EF:669 | EvalForce | X1 `coefY,coefY_thet,coefY_zeta,coefY_s` | `(mn_IP,nGP)` |
| D12 | EF:683 | EvalForce | `F_X1_GP_IP, F_X1ds_GP_IP` | `(nGP,modes_X1)` |
| D13 | EF:699 | EvalForce | `F_MHD3D%X1` (raw assembled, before BC/precond) | `(nBase,modes_X1)` |
| D14 | EF:≈757 / 773 / 788 | EvalForce | X2 `coefY*`, `F_X2_GP_IP,F_X2ds_GP_IP`, `F%X2` raw | as X1 |
| D15 | EF:825 / 840 | EvalForce | `F_LA_GP_IP`, `F%LA` raw | `(nGP,modes_LA)`, `(nBase,modes_LA)` |
| D16 | EF:876 | EvalForce | `F%X1(nBase,:)`, `F_b_X1`, `Force_b_X1` (free boundary) | `(modes_X1)` |
| D17 | EF:884, 934, 986 | EvalForce | `F%X1`, `F%X2`, `F%LA` after `applyBCtoRHS` (before precond/ApplyBC_Fstrong) | `(nBase,modes)` |
| D18 | EF:1042 (end) | EvalForce | final `F%X1,F%X2,F%LA` | `(nBase,modes)` |
| D19 | EF:1627-1634 | EvalBoundaryForce | `X1_condensed,I_spectral,J_h_boundary,coefY,F_b_X1,F_b_X2, spectral_width` | `(mn_IP)`, `(modes)`, scalar |

Test isolation: dump D1 (input dofs) plus the profile arrays D7, replay in C, compare D2-D6 for EvalAux; D6+D7 for EvalEnergy (D9); D6+D3+D7 for the EvalForce pointwise stage (D10, D11); D11 + base tables for D12-D13, which is independent of BC/precond; D13->D17/D18 tests BC + precond.

## 11. Open questions

1. Compiler flags used for the pinned build (`-O2/-O3`, `-ffast-math`, `-ffp-contract`, `-fexternal-blas`, `-fblas-matmul-limit`, OpenMP SIMD on): determines whether intrinsic `MATMUL`, the `!$OMP SIMD` reductions and FMA contraction can be reproduced bitwise. Check `CMakeLists.txt`/build log of the reference binary.
2. gfortran `MATMUL` summation order for `(1 x q)*(q x (d+1))` and `(q x (d+1))*(d+1)` at runtime sizes (inline for small constant sizes only; here sizes are runtime so it calls `libgfortran` `matmul_r8`): probably ascending-k with blocking for large sizes. Verify with a dump (D12->D13).
3. Which BLAS the reference uses for DGEMV (OpenBLAS/MKL/reference): partial-sum order and FMA use inside DGEMV affect results at the `1e-16*sqrt(mn_IP)` level. Decide on tolerance (suggest relative `1e-12` on forces) or link the same BLAS.
4. `mn_IP` formula and `mn_nyq` (see `design_fbase_base.md`); needed for memory estimates and the 3D dummy shape in the `eval_all` call. Confirm `mn_nyq(1)*mn_nyq(2)==mn_IP`.
5. `PrecondType<=0` branch for LA does mass solve before BC while X1/X2 apply BC first; ensure the C version keeps both orders. Is `PrecondType<=0` used in any test case? Default is 1.
6. Free-boundary `Force_b_X2` (EF:874) reads `F_MHD3D%X2(nBase,:)` after `par_Wait(req1)` but before `par_Wait(req2)` (the X2 wait is at EF:~925); with 1 rank no issue, with MPI it is a possible race. Non-issue for the single-rank C port, but note for MPI.
7. `EvalAux` with `JacCheck=1` and error: `MAXLOC(detJ(:,:))` (EF:~364) is over the full array while `MINLOC` is over the local range, only matters for the warning text.
8. `EvalForce` with `noBC` is dead code (EF:1036-1041): confirm no caller passes it (grep shows none).
9. `Gh11, Gh22` are computed and stored every EvalAux but only used by BuildPrecond; consider computing them lazily (B-note).
10. Profile evaluation (`eval_at_rho`) belongs to the profile module (`design_mhd3d_init.md`/profiles note), only the call sites are documented here.
11. Stack size: the `EvalForce` automatic arrays are `~(8*mn_IP*nGP + 5*nGP*modes)*8` bytes. The Fortran build must use a large stack/`-fmax-stack-var-size`/`ulimit -s unlimited` or `-fopenmp` heap arrays; irrelevant for the C port (heap).
