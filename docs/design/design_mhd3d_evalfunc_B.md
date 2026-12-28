# Design note: mhd3d_evalfunc preconditioner (BuildPrecond / ApplyPrecond)

Files (all under `upstream/src/`): `EF` = `functionals/mhd3d/mhd3d_evalfunc.F90`, `MIN` = `functionals/mhd3d/mhd3d_minimize.F90`, `M3` = `functionals/mhd3d/mhd3d.F90`, `VARS` = `functionals/mhd3d/mhd3d_vars.F90`, `SMB` = `base/bsplines/sll_m_spline_matrix_banded.F90`.
Line numbers in `EF` inside BuildPrecond are +-1 where marked with `~` (two grep passes disagreed by one line in places).
Companion notes: `design_mhd3d_evalfunc_A.md` (EvalAux/EvalForce), `design_sbase_sgrid.md` (banded matrix, R/A_axis/edge), `design_hmap.md`.

## 1. Routines in scope, callers, rebuild frequency

| Routine | Where | Role |
|---|---|---|
| `InitializeMHD3D_evalFunc` (precond part) | EF:157-197 | allocates `D_buf(nGP,13)`, pointers, and one banded matrix per mode and variable |
| `BuildPrecond()` | EF:1111-1530 | integrands `D**(iGP)`, assembly, BC rows, factorisation |
| `ApplyPrecond(nBase,precond,F_inout)` | EF:1537-1551 | `precond%solve_inplace(1,F)` = DGBTRS |
| `sll_t_spline_matrix_banded` methods `init/reset/add_element/get_element/set_element/factorize/solve_inplace` | SMB:63-263 | storage and LAPACK calls |
| `FinalizeMHD3D_evalFunc` (precond part) | EF:1719-1745 | frees matrices (MPIroot only) |

Callers:
* `BuildPrecond` is called **only** from `EvalForce`, EF:604-606, immediately after the optional `EvalAux` (EF:592-595) and **before** the force loops. It is called unconditionally on every `EvalForce` call when `PrecondType>0`. Nothing is cached between calls: the matrices are rebuilt and re-factorised each time, from the `EvalAux` arrays of `dofs_in`.
* `ApplyPrecond` is called at the end of `EvalForce`, per mode, three times (X1 EF:~885-893, X2 EF:~936-944, LA EF:~988-996), after `applyBCtoRHS` of the force vector and before `par_Bcast`.
* `EvalForce` call sites (so BuildPrecond frequency):
  * `MIN:219` in `MinimizeMHD3d_ResetDescent` (once per reset, callEvalAux=F, after explicit `EvalAux` at MIN:216).
  * `MIN:532` in `MinimizeMHD3D_descent`, once per **accepted** iteration (after `EvalEnergy(temp_dofs(1),.TRUE.,..)` at MIN:492 which already called EvalAux). Rejected steps (detJ<0, MIN:493-513, or dW too large) never call EvalForce, hence no BuildPrecond.
  * `M3:809` (once, after init/restart, callEvalAux=F).
  * `M3:1390` in the free-boundary outer loop (`EvalForce(vars%dofs(0),.TRUE.,...)`, callEvalAux=T), once per boundary update.
  * Net rule: **one BuildPrecond (all modes, 3 variables) per accepted minimizer iteration**, plus 1-2 at start. With maxIter ~ 1e4-1e5 this is the dominant per-iteration cost besides EvalAux.
* The preconditioner is "frozen" within one `EvalForce` call only; it is therefore always consistent with the current state, and the C port must not cache it across iterations (would change results).

## 2. Data structures

Module variables in EF (lines 92-100):
* `D_buf(1:nGP,13)` (REAL64, column major, `nGP=(degGP+1)*nElems`), with pointer views of length nGP: col1 `DX1_tt`, 2 `DX1_tz`, 3 `DX1_zz`, 4 `DX1`, 5 `DX1_ss`, 6 `DX2_tt`, 7 `DX2_tz`, 8 `DX2_zz`, 9 `DX2`, 10 `DX2_ss`, 11 `DLA_tt`, 12 `DLA_tz`, 13 `DLA_zz` (EF:161-176). Allocated only if `PrecondType>0`. Set to 0 at every build (EF:1143), then filled for `iGP=nGP_str:nGP_end` (the local MPI radial range), then summed over ranks by `par_AllReduce(D_buf,'SUM')` (EF:1241). Single rank: nGP_str=1, nGP_end=nGP, AllReduce is the identity.
* `precond_X1(modes_str:modes_end)`, `precond_X2(...)`, `precond_LA(...)`: arrays of `sll_t_spline_matrix_banded`, one matrix per Fourier mode (index = global mode index; with MPI each rank holds only its slice `modes_str:modes_end`; single rank: 1:modes). Created in EF:179-197 with `init(n=nBase, kl=deg, ku=deg)`, deg and nBase of the respective base (X1 and X2 share deg; LA may differ).
* Banded matrix (SMB:63-93): `q(1:2*kl+ku+1, 1:n)`, i.e. `ldab = 3*deg+1` rows, LAPACK DGBTRF layout. Element A(i,j) (1-based) sits in `q(kl+ku+1+i-j, j) = q(2*deg+1+i-j, j)`. Valid band: `max(1,j-ku) <= i <= min(n,j+kl)` (asserted only in debug builds, SMB:157-158). Diagonal is row `2*deg+1`. Rows `1..deg` are the fill-in area for pivoting (zero before factorisation). `ipiv(1:n)` INT32. Flag `factorized`.
* After `factorize`, `q` holds L multipliers and U (U has up to `kl+ku = 2*deg` superdiagonals), `ipiv` the row interchanges. The matrix is **not** restored; `reset` (SMB:96-103) zeroes `q` and `ipiv` and clears the flag.
* Per-thread scratch in BuildPrecond: `D_mn(1:nGP)` (PRIVATE, allocated before the parallel region, EF:1245), `P_BCaxis(1:deg+1,1:2*deg+1)`, `P_BCedge(nBase-deg:nBase, nBase-2*deg:nBase)` (FIRSTPRIVATE, zeroed per mode; lower bound of the second index of P_BCedge is `nBase-2deg`, may be <=0 for tiny nBase).
* Free boundary only: `Precond_b_X1(modes_X1)`, `Precond_b_X2(modes_X2)` (VARS:106-107, initialised 1.0 in M3:536-537), written per mode in BuildPrecond; scalars `DX1_nn`, `DX2_nn`.
* Inputs read (all from EvalAux, shape `(mn_IP, nGP_str:nGP_end)`, theta fastest, see design_hmap.md): `bbcov_sJ, sJ_p, sJ_h, sdetJ, b_thet, b_zeta, dX1_dthet, dX2_dthet, dX1_ds, dX2_ds, Jh_dq1, Jh_dq2, gtt_dq1, gtz_dq1, gzz_dq1, gtt_dq2, gtz_dq2, gzz_dq2, g_t1, g_t2, g_z1, g_z2, Gh11, Gh22, g_tt, g_tz, g_zz`; plus 1-D `w_GP(nGP)`, `phiPrime2_GP(nGP_str:nGP_end)`; from bases: `base_GP, base_ds_GP (0:degGP,0:deg,nElems)`, `base_offset(nElems)` (1-based first dof of the element), `Xmn(2,modes)` INTEGER (m, n*nfp), `snorm_base(modes)`, `zero_odd_even(modes)`, `nDOF_BC(tBC)`, `R_axis(deg+1,deg+1,tBC)`, `A_axis(.,deg+1,tBC)`, `R_edge`, `A_edge` (design_sbase_sgrid.md 4.8), BC types `X1_BC_type(1:2,modes)` (index `BC_AXIS`,`BC_EDGE`).

## 3. BuildPrecond: exact math

### 3.1 What is approximated
The full force is the derivative of W = int (p + B^2/2) detJ. BuildPrecond (doc comment EF:1103-1110) builds a **radially 1-D, mode-diagonal** approximation of the Hessian of W with respect to the spline dofs of X1, X2 and lambda (LA), i.e. for each mode (m,n) a matrix

K_ij = int_0^1 [ d_s phi_i  <D_ss>(s) d_s phi_j  +  phi_i <D_mn>(s) phi_j ] ds * norm_mn,

with `<D_mn> = <D> + m^2 <D_tt> - m*n <D_tz> + n^2 <D_zz>` (m, n = `Xmn(1)`, `Xmn(2)`, n includes nfp). The couplings between different (m,n) and between X1,X2,LA are dropped, the angular dependence is averaged over the mn_IP points (mean = `smn_IP=1/mn_IP`), and only terms with second derivatives of the same variable are kept (X1-X1: d_s and angular parts; X2-X2 likewise; LA-LA: only angular terms, no s-derivative). `Jac_dq3`/`gij_dq3` terms are omitted (EF:1109).
The integration weight `w_GP(iGP)` (Gauss weight times 0.5*ds of the element) is folded into the D arrays, so assembly is a plain sum over Gauss points.

### 3.2 Step 0: free-boundary scalars (only if `FreeBoundary`; EF:1146-1164)
```
DX1_nn=0; DX2_nn=0
OMP PARALLEL DO REDUCTION(+:DX1_nn,DX2_nn)   ! i_mn = 1..mn_IP, STATIC
   qloc = (X1_boundary(i_mn), X2_boundary(i_mn), zeta_IP(i_mn))
   dJh_dq1 = hmap%eval_Jh_dq(qloc,(1,0,0)); dJh_dq2 = hmap%eval_Jh_dq(qloc,(0,1,0))
   DX1_nn += Bext_squared(i_mn)*dJh_dq1*dX2_dthet_boundary(i_mn)       ! (B*dJ1)*dX2dt, left to right
   DX2_nn += Bext_squared(i_mn)*dJh_dq2*dX1_dthet_boundary(i_mn)
DX1_nn = -0.5*smn_IP*DX1_nn      ! NOTE: literal 0.5 (default REAL, exact in binary), (-0.5*smn_IP)*DX1_nn
DX2_nn =  0.5*smn_IP*DX2_nn
```
The OpenMP reduction makes the sum order thread-count dependent (see 6). For bit-identical results the C code should use a fixed order (see 8).

### 3.3 Step 1: Gauss-point integrands (loop over `iGP = nGP_str..nGP_end`, EF:1168-1234)
`smn_IP = 1/REAL(mn_IP)`, `smn_IP_w_GP = smn_IP*w_GP(iGP)` (EF:~1172). Every `SUM(...)` below runs over the first index `i=1..mn_IP` of the (mn_IP,nGP) arrays, **sequentially in increasing i** (the elementwise expression is evaluated first, then accumulated, starting from 0.0). Every product/sum inside is evaluated left to right as written in Fortran; `x**2` = `x*x`. Write the C code with the same parenthesisation and avoid FMA contraction (`-ffp-contract=off`).
Let, per point i (suppress `(i,iGP)`): `bs=bbcov_sJ, sJp=sJ_p, sJh=sJ_h, sd=sdetJ, bt=b_thet, bz=b_zeta`.

X1 (arrays use dX2, hmap derivatives w.r.t. q1):
```
DX1_ss = w * SUM( bs * (sJp*dX2_dthet)**2 )
DX1    = w * SUM( (sJh*Jh_dq1) * ( bs*(sJh*Jh_dq1)
                    - sd*( bt*( bt*gtt_dq1 + 2.0*bz*gtz_dq1 ) + bz*bz*gzz_dq1 ) ) )
DX1_tt = w * SUM(  bs*(sJp*dX2_ds)**2
                 + bt*sd*( ( 2.0*(sJp*dX2_ds)*( bt*g_t1 + bz*g_z1 ) ) + bt*Gh11 ) )
DX1_tz = w * SUM( bz*sd*( ( 2.0*(sJp*dX2_ds)*( bt*g_t1 + bz*g_z1 ) ) + bt*2.0*Gh11 ) )
DX1_zz = w * SUM( bz*bz*sd*Gh11 )
```
X2 (arrays use dX1, q2 derivatives; note the sign `-(...)`):
```
DX2_ss = w * SUM( bs * (sJp*dX1_dthet)**2 )
DX2    = w * SUM( (sJh*Jh_dq2) * ( bs*(sJh*Jh_dq2)
                    - sd*( bt*( bt*gtt_dq2 + 2.0*bz*gtz_dq2 ) + bz*bz*gzz_dq2 ) ) )
DX2_tt = w * SUM(  bs*(sJp*dX1_ds)**2
                 + bt*sd*( ( -( 2.0*(sJp*dX1_ds)*( bt*g_t2 + bz*g_z2 ) ) ) + bt*Gh22 ) )
DX2_tz = w * SUM( bz*sd*( ( -( 2.0*(sJp*dX1_ds)*( bt*g_t2 + bz*g_z2 ) ) ) + bt*2.0*Gh22 ) )
DX2_zz = w * SUM( bz*bz*sd*Gh22 )
```
LA (`pp2 = phiPrime2_GP(iGP)`):
```
DLA_tt =        w*pp2*SUM( g_zz*sd )      ! evaluated as ((w*pp2)*SUM)
DLA_tz = -2.0*w*pp2*SUM( g_tz*sd )        ! ((-2.0*w)*pp2)*SUM
DLA_zz =        w*pp2*SUM( g_tt*sd )
```
Detailed parse notes (EF:1174-1233): `b*c*d*e` is `((b*c)*d)*e`; `2.0_wp*bz*gtz` is `(2*bz)*gtz`; `smn_IP_w_GP*SUM(..)` multiplies after the sum; in `DX1_tt` the term is `bs*(..)**2 + bt*sd*(...)` i.e. `(bs*sq) + ((bt*sd)*(...))` summed elementwise before the `SUM`. The literal `2.0_wp` is double.
Result: 13 doubles per Gauss point, stored in `D_buf`. Zeroing + all-reduce: EF:1143, 1241.

The numerator checks: if `SUM(ABS(DX1_ss)) < nGP*1e-10`, a warning is printed on rank 0 (EF:~1255, X2 ~1337); LA prints a warning per mode if `SUM|D_mn| < nGP*1e-10` (EF:~1437). Warnings only, no change of results.

### 3.4 Step 2: per-mode assembly, X1 (EF:1245-1327; X2 EF:1328-1412 identical with DX2*, X2 base/BC; LA EF:1413-1491 below)
For `iMode = modes_str..modes_end` (independent, OMP parallel static):
```
norm_mn = 1.0/snorm_base(iMode)                    ! snorm_base = 1/(2pi*2pi) for (0,0), else 2/(2pi*2pi) (fbase.F90:294-296); norm_mn is its reciprocal, computed by division
reset matrix (q=0, ipiv=0)
m = Xmn(1,iMode) (int), n = Xmn(2,iMode) (int)
D_mn(1:nGP) = ((DX1 + REAL(m*m)*DX1_tt) - REAL(m*n)*DX1_tz) + REAL(n*n)*DX1_zz     ! left to right per element
```
The integer products `m**2`, `m*n`, `n**2` are exact integers converted to double before multiplying (mixed INTEGER*REAL).
Element loop (iGP running 1,.. in steps of degGP+1, EF:~1273-1291):
```
iGP = 1
for iElem = 1..nElems:                       ! ascending
  iBase = base_offset(iElem)
  for i = 0..deg:  for j = 0..deg:          ! i outer, j inner
     val = SUM_{k=0..degGP}( base_ds_GP(k,i,iElem)*DX1_ss(iGP+k)*base_ds_GP(k,j,iElem)
                           + base_GP(k,i,iElem)*D_mn(iGP+k)*base_GP(k,j,iElem) ) * norm_mn
     q(A(iBase+i, iBase+j)) += val           ! add_element: q = q + val
  iGP += degGP+1
```
Per k the term is `((ds_i*DSS)*ds_j) + ((b_i*D)*b_j)`; the SUM accumulates k ascending from 0.0; the result is then multiplied by `norm_mn` (X1, X2: `(SUM(...))*norm_mn`, EF:~1281-1285). Matrix entries shared by neighbouring elements (overlapping dofs for continuity > -1) accumulate in element order: entry = `((0+v_e1)+v_e2)+...`. Since `q` starts at exact 0.0, the first add is exact.
LA (EF:1430-1460): `D_mn = ((m*m*DLA_tt - m*n*DLA_tz) + n*n*DLA_zz) * norm_mn` (here `norm_mn` multiplies the whole bracket **inside D_mn**), and the entry is `SUM_k( base_GP(k,i)*D_mn(iGP+k)*base_GP(k,j) )` **without** the `*norm_mn` afterwards and without an s-derivative term. If `zero_odd_even(iMode)==MN_ZERO` (cannot occur if LA excludes (0,0)): no assembly, `q(diag)=1.0` for `iBase=1..nBase` (set_element) and then the BC step still runs.

### 3.5 Step 3: free-boundary diagnostic (X1: EF:~1292; X2: ~1374)
```
if FreeBoundary: Precond_b_X1(iMode) = get_element(nBase,nBase) + DX1_nn*norm_mn      ! BEFORE BC rows are applied
```
(`DX1_nn` from 3.2). `Precond_b_X2` likewise with `DX2_nn`. This value is used by the free-boundary minimiser (`M3:1396-1397`, BFGS/LBFGS/SR1 `get_update`).

### 3.6 Step 4: strong BC rows (X1: EF:~1294-1326, X2: ~1376-1411, LA: ~1462-1491)
`R_axis, A_axis, R_edge, A_edge` are the matrices described in design_sbase_sgrid.md 4.8. Per mode:
```
P_BCaxis = 0 ; P_BCedge = 0
tBC = BC_Type(BC_AXIS,iMode) ; nD = nDOF_BC(tBC)
if nD > 0:                                                    ! axis
   for i=1..deg+1: for j=1..min(deg+i,nBase): P_BCaxis(i,j) = get_element(i,j)       ! i outer
   P_BCaxis(:,1:min(2deg+1,nBase)) = MATMUL( R_axis(:,:,tBC), P_BCaxis(:,1:min(2deg+1,nBase)) )
   P_BCaxis(1:nD, 1:deg+1) = A_axis(1:nD,:,tBC)               ! replaces rows 1..nD, columns 1..deg+1; columns deg+2.. of those rows were set 0 by R (R has zero rows 1..nD)
   for i=1..deg+1: for j=1..min(deg+i,nBase): set_element(i,j,P_BCaxis(i,j))
tBC = BC_Type(BC_EDGE,iMode) ; nD = nDOF_BC(tBC)
if nD > 0:                                                    ! edge
   for i=nBase-deg..nBase: for j=max(1,i-deg)..nBase: P_BCedge(i,j) = get_element(i,j)
   P_BCedge(:,max(1,nBase-2deg):nBase) = MATMUL( R_edge(:,:,tBC), P_BCedge(:,max(1,nBase-2deg):nBase) )
   P_BCedge(nBase-nD+1:nBase, nBase-deg:nBase) = A_edge(nBase-nD+1:nBase,:,tBC)
   for i=nBase-deg..nBase: for j=max(1,i-deg)..nBase: set_element(i,j,P_BCedge(i,j))
```
Notes: (a) only entries inside the original band `(i,j)` loops are written back, other MATMUL products (outside the band for that row) are discarded. (b) Rows and columns that are not part of `1:deg+1` / `nBase-deg:nBase` rows are untouched. (c) MATMUL contracts over the row index of R (size deg+1) in ascending order (gfortran inline/library MATMUL, plain triple loop, no BLAS unless `-fexternal-blas`). (d) With defaults: X1/X2 edge = `BC_TYPE_DIRICHLET` (M3:316,334, nD=1), LA edge = `BC_TYPE_OPEN` (M3:358, nD=0 -> skipped); axis type = m-dependent `-min(deg+1,m)` (M3:321, 339, 362) or a fixed type per `zero_odd_even` class (M3:306-309, 350-353).

### 3.7 Step 5: factorisation (EF:1493-1526)
Three separate OMP parallel loops over modes (X1, X2, LA); each calls `factorize()`: (SMB:212-238)
`CALL DGBTRF(n=nBase, n=nBase, kl=deg, ku=deg, q, ldab=2*kl+ku+1=3*deg+1, ipiv, info)`; `info<0` or `info>0` aborts (`SLL_ERROR`). `kl=deg < 32`, so reference LAPACK takes the unblocked path (DGBTF2: partial pivoting by IDAMAX, DSCAL by reciprocal pivot, DGER rank-1 update restricted to `ku+ju` columns). Rounding therefore matches an LU implemented as in DGBTF2 with the same operation order; a vendor LAPACK/OpenBLAS may differ.

## 4. ApplyPrecond

For each variable V in (X1, X2, LA), at the end of `EvalForce` (after the force vector `F_MHD3D%V(1:nBase,iMode)` has been assembled and reduced over MPI ranks; see design_mhd3d_evalfunc_A.md):
1. `applyBCtoRHS(F%V(:,iMode), V_BC_type(:,iMode))` per mode (OMP parallel, static; EF:~877-883 / ~927-934 / ~979-986). This is the sbase routine that zeroes/combines the rows of the RHS belonging to the BC dofs (design_sbase_sgrid.md 4.8; uses R/A matrices, same BC types as in 3.6).
2. If `PrecondType>0`: per mode, `ApplyPrecond(nBase, precond_V(iMode), F%V(:,iMode))` (OMP parallel static over `modes_str:modes_end`), which is exactly
   `DGBTRS('N', n=nBase, kl=deg, ku=deg, nrhs=1, q, ldab=3*deg+1, ipiv, bx=F, ldb=nBase, info)` (SMB:241-263). `info<0` aborts. The matrix must be factorised (assert in debug builds only).
   DGBTRS 'N': for j=1..n-1: `lm=min(kl,n-j)`; swap `b(j)<->b(ipiv(j))` if `ipiv(j)!=j`; `b(j+1:j+lm) -= b(j)*q(kl+ku+2:kl+ku+1+lm, j)` (DGER, multipliers stored in L part). Then back substitution with U (DTBSV upper, non-unit, bandwidth `kl+ku=2*deg`): for j=n..1: `b(j) /= q(kl+ku+1,j)`; `b(max(1,j-kl-ku):j-1) -= b(j)*q(kl+ku+1-(j-i), j)` (column-oriented, i descending in the update). Port exactly this order (reference LAPACK/BLAS: DTBSV with `incx=1`, column sweep).
3. If `PrecondType<=0`: X1, X2: `ApplyBC_Fstrong(1|2,F)` (EF:~896-900, ~947-951); LA: `LA_base%s%mass%solve_inplace(1,F%LA(:,iMode))` (OMP parallel, EF:~999-1005) followed by `ApplyBC_Fstrong(3,F)`.
4. `par_Bcast` of the mode slices (X1, X2) or `par_IBcast` (LA) follows; irrelevant for a single rank.

The preconditioned force is what the minimiser uses as the descent direction (`MIN:~474-482`, `AXBY(1,dofs(0),dt,force(0))` or the velocity update). `Fnorm = sqrt(force%norm_2())` (MIN:535) is therefore the norm of the **preconditioned** force; changing the preconditioner changes convergence criteria and iteration counts.

## 5. PrecondType options and defaults

* Read in `M3:109`: `PrecondType = GETINT("PrecondType", Proposal=1)`. Declared `VARS:66` with comment `-1: off, 1: ..`. Also listed as a known parameter in `python/gvec/util/params.py:797` (no further semantics there).
* The code only ever tests `PrecondType.GT.0` (EF:157, 605, 884, 935, 987) or `.LE.0` (EF:896, 947, 1007). So any value >0 gives the identical radial banded preconditioner described above; any value <=0 disables BuildPrecond/ApplyPrecond (then `ApplyBC_Fstrong` and, for LA, the mass-matrix solve are used instead). Default = 1 (on). Memory (`D_buf`, matrices) is only allocated when `PrecondType>0` (EF:157), so PrecondType must not change after init.
* Free boundary: additional `free_boundary_precond_boundary` (logical, default .TRUE., M3:532; forced .FALSE. for BFGS, dBFGS, SR1, lBFGS, M3:568-590) decides whether `Force_b/Precond_b` is used in the boundary update (M3:1393-1397). `Precond_b_*` is only meaningful when `FreeBoundary` and `PrecondType>0`.

## 6. OpenMP regions and reductions

All directives `SCHEDULE(STATIC)`; none contain a floating-point reduction except the free-boundary one.
| Region | Loop | Shared / private | Reduction |
|---|---|---|---|
| EF:1151-1161 (free boundary) | `i_mn=1..mn_IP` | `DEFAULT(SHARED)`, private `qloc,dJh_dq1,dJh_dq2,i_mn` | **`REDUCTION(+:DX1_nn,DX2_nn)`**: per-thread partial sums over contiguous static chunks, combined in implementation-defined order. Result depends on thread count at the rounding level. |
| EF:1166-1236 | `iGP=nGP_str..nGP_end` | writes `D_buf(iGP,:)` (disjoint), private `iGP,smn_IP_w_GP` | none; each `SUM` over `i_mn` is serial inside the thread. Thread-count independent. |
| EF:~1259-1326 / ~1342-1411 / ~1421-1491 | `iMode=modes_str..modes_end` (X1, X2, LA) | private `iMode,iGP,D_mn,iElem,i,j,iBase,tBC,nD,norm_mn`; `FIRSTPRIVATE(P_BCaxis,P_BCedge)`; each mode owns its matrix (and `Precond_b_X1(iMode)`) | none. Thread-count independent. |
| EF:1496-1503, 1508-1515, 1520-1527 | `iMode`: `factorize()` | disjoint matrices | none |
| `EvalForce` apply loops (EF:~887-893, ~938-944, ~990-996) | `iMode`: DGBTRS per mode | disjoint columns of F | none |
`par_AllReduce(D_buf,'SUM')` (EF:1241): with 1 rank no-op. With R ranks every entry is `sum of R values` where all but one are exact 0.0, so it is exact in any order.
Thread-count independence of the matrices (except `DX*_nn`) is obtained because parallelism is over modes or Gauss points and every sum is intra-thread. The C port can keep this property; use a serial or fixed-chunk tree sum for `DX1_nn/DX2_nn`.
## 7. Why it is expensive: cost, restructuring, GPU

Notation: `E=nElems`, `d=deg`, `G=degGP+1` points per element, `nGP=E*G`, `P=mn_IP=mn_nyq(1)*mn_nyq(2)`, `M1,M2,ML` = modes of X1, X2, LA (M1+M2+ML ~ 3 x (2*mmax+1)*nmax-ish; for mn_max=(m,n) sincos or cos only: about `(m+1)(2n+1)`), `nBase` = number of radial dofs (about `E+d` for a full spline with continuity d-1, see design_sbase_sgrid.md; it is the matrix size).

Operation counts per BuildPrecond (one per accepted iteration):
1. Integrands: `nGP*P` points x ~ 150 flops (X1: ~45, X2: ~45, LA: ~6, plus 2 sums), reading ~27 arrays of size `P*nGP` (memory-bound: ~ `27*8*P*nGP` bytes, e.g. P=2000, nGP=300: 130 MB). Scales as `E*G*P`.
2. Assembly: `(M1+M2+ML)*E*(d+1)^2` calls of `add_element`, each with a `SUM` over G terms of ~5 flops (X1, X2; LA ~2) plus the call/indirection (polymorphic type, assert-free in release, but non-inlinable via `SELECT TYPE` + type-bound call). Example: d=5, G=6, E=20, 3*300 modes -> 6.5e5 add_element calls and 4e6 flops per build; E=100, 3*500 modes -> 5.4e6 calls and 3e7 flops. Plus the `D_mn` construction: `3*M*nGP` x 7 flops.
3. BC rows: per mode two small MATMULs `(d+1)x(d+1)` times `(d+1)x(2d+1)` plus `~ (d+1)(2d+1)` `get_element` and `set_element` calls each: ~200 calls/mode (d=5), negligible relative to 2.
4. Factorisation: DGBTF2 `~ nBase * kl*(kl+ku)` flops x2 = `~2*nBase*2*d^2 ~ 100*nBase` for d=5, per mode; `3*M*100*nBase` total (E=100: ~ 1.5e7*... similar to 2.). Dominated by per-mode small-matrix overhead, not by flops.
5. Apply: DGBTRS `~ 2*nBase*(kl+kl+ku)*2 ~ 12*d*nBase` flops per mode, 3 variables. Cheap but called `M` times serially per thread.
The gprof 47 % in BuildPrecond is split roughly (expected, to be confirmed by the PERFON tags `loop_1`, `modes_loop_1..3`, `modes_loop_4..6`) between (1) memory-bound `loop_1` (scales with P*nGP, no dependence on modes) and (2) `modes_loop_1..3`. For high mode counts (2) dominates since it scales with `modes*E*(d+1)^2*G` and has an `add_element` call per matrix entry per element: **millions of calls per build**, each doing the index calc `kl+ku+1+i-j`, a load, an add and a store (plus the SUM over G elements with 5 loads from `base_GP`, `base_ds_GP`, `D_mn`, `DX1_ss`).

### Restructuring ideas that preserve rounding
* **Mode-independent parts hoisted**: the `DX*_ss` and the `base_ds_GP(k,i,e)*DX1_ss(iGP+k)` products do not depend on the mode. Note the exact expression is `((ds_i*DSS)*ds_j) + ((b_i*D)*b_j)` summed over k: `(ds_i*DSS)` can be precomputed per `(e,i,k)` once per build (same value, identical rounding), as can `T_ij,k = (ds_i*DSS_k)*ds_j` for all (e,i,j,k): size `E*(d+1)^2*G`, mode independent. Then per mode only `((b_i*D_mn,k)*b_j)` is evaluated and added; the bracket `T + U` is formed per k with the same rounding, then summed over k ascending and multiplied by `norm_mn`. This removes about half of the multiplies. For LA only the `(b_i*D)*b_j` part.
* **Direct band storage / batched assembly**: write straight into the LAPACK band array `q[(2d+1+i-j) + ldab*(j-1)]` (0-based adjust), no function call, no assert. For elements, the local (d+1)x(d+1) block is added to the global band; keep the order of accumulation over elements (ascending) per entry. Accumulation order per entry is the only constraint; entries are independent, so loops over (i,j) and modes can be reordered freely (vectorise over modes: `D_mn` for several modes at once; per-entry sum over k stays sequential).
* **Mode-batched layout**: store `D_mn` as `(nGP, nModesBlock)` or store all matrices in a single array `q[mode][ldab][nBase]` to enable one OMP/GPU kernel over `(mode, element, i, j)` followed by a serial (per-entry) element accumulation; because adjacent elements overlap only in `d` rows/cols at the interface, accumulate with a fixed order: first all contributions of element e, then e+1 (colour elements even/odd to run in parallel while preserving order requires care: entry (i,j) in the overlap receives `v_e + v_{e+1}` in that order; this is a 2-term sum for `d`-overlap of continuity d-1 and more terms only for continuity < d-1, so parallel colouring is safe if the first-added value is exactly element e and then e+1).
* **Zero-init**: `reset()` zeroes `q(3d+1,nBase)` and `ipiv`; keep (the fill-in rows must be 0 before DGBTRF).
* **BC rows**: do per mode after assembly, keep as scalar code (small).
* **Fusing D arrays**: the 13 arrays can be computed in one pass over (i_mn) per (iGP) with 13 accumulators; the summation order per accumulator (i ascending) must be retained. The mn_IP axis is the contiguous axis, so the SUM is a sequential dependent chain per array: the compiler cannot vectorise it without `-ffast-math`. Do the 13 independent chains interleaved (ILP) or process several iGP at once (vectorise across iGP, keep i sequential): rounding stays identical.
* **Avoid FMA** (`-ffp-contract=off`) unless the Fortran reference was built with it (see open questions).
* **Factorisation**: keep DGBTF2 semantics (see 3.7). Many tiny independent matrices (`3*M` matrices of size `nBase` x `3d+1`): suitable for batched execution. Pivoting: partial pivoting by max |a| over `kl+1` entries (first max in case of ties, IDAMAX). The matrices are SPD-ish but pivot decisions can still matter for rounding, so keep pivoting (dgbtrf, not dpbtrf).
* **Caching across calls**: not allowed (see 1), but if the D arrays have not changed (e.g. repeated EvalForce on the same dofs, `M3:809` after init) nothing can be reused either because BuildPrecond is deterministic; one could skip rebuilding only if the state is bitwise identical (not worth it).

### GPU suitability
* `loop_1`: embarrassingly parallel over `iGP` (13 independent sequential sums of length P), memory-bound: good on GPU if the EvalAux arrays already live on the GPU. One warp per iGP with a **sequential** in-order sum (not a tree) reproduces the Fortran rounding; a tree reduction would change rounding (ulp-level) and is then not "same up to rounding" bitwise but still within tolerance.
* Assembly: parallel over `(mode, element, i, j)`: high parallelism; per-entry k-sum is only G~6 terms. Good.
* BC rows/factorisation/solve: batched small banded LU (band width `2d+1`, n~E*d); per matrix sequential in j; parallel over modes (`3*M` ~ 1e3). DGBTRS has `nrhs=1` and is latency-bound: only worthwhile if data stay on the GPU. Pivot search per column is a small reduction. Moderate suitability; the host-device transfers of force/matrices decide.
* Overall: assembly + integrands are GPU-friendly; factorise/solve are CPU-friendly with OpenMP over modes. A reasonable first C target is OpenMP over modes with restructured assembly (above).

## 8. Porting notes and suggested C API

```c
typedef struct {            /* per mode banded LU, LAPACK DGBTRF layout, column major */
  int n, kl, ku, ldab;      /* ldab = 2*kl+ku+1 */
  double *q;                /* ldab*n, A(i,j) (1-based) at q[(kl+ku+i-j) + ldab*(j-1)] (0-based row) */
  int *ipiv;                /* n, 1-based LAPACK pivots */
  int factorized;
} banded_t;

typedef struct {            /* one per variable (X1, X2, LA) */
  int modes_str, modes_end, nBase, deg;
  banded_t *mat;            /* index iMode-modes_str */
} precond_var_t;

typedef struct {
  int PrecondType, nGP, nGP_str, nGP_end, mn_IP, degGP, nElems;
  double *D_buf;            /* nGP x 13, column major (order in section 2) */
  double DX1_nn, DX2_nn;    /* free boundary */
  double *Precond_b_X1, *Precond_b_X2;
  precond_var_t X1, X2, LA;
} precond_t;

int  precond_init(precond_t*, const base_t *X1, const base_t *X2, const base_t *LA, int PrecondType);
void precond_build_integrands(precond_t*, const evalaux_t *aux, const double *w_GP, const double *phiPrime2_GP);  /* section 3.3, fills D_buf */
void precond_build_free_boundary(precond_t*, ...);                          /* 3.2 */
void precond_build(precond_t*, const evalaux_t*, const base_t*X1, const base_t*X2, const base_t*LA,
                   const int *X1_BC_type /*[2*modes]*/, const int *X2_BC_type, const int *LA_BC_type);   /* 3.4-3.7 */
void precond_apply(const precond_var_t*, int iMode, double *F /*nBase*/);    /* DGBTRS */
void precond_free(precond_t*);
```
Porting rules:
1. Implement `banded_*` as in SMB; `add_element/get_element/set_element` as macros/inline; DGBTRF/DGBTRS from a **reference LAPACK** (link `-llapack` reference or port DGBTF2/DGBTRS+DGER+DTBSV; do not link OpenBLAS threaded kernels if bitwise comparison is required).
2. Replicate indexes (1-based `iBase`, `base_offset` -> 0-based carefully; `iGP=1` -> 0).
3. Keep the expression trees of 3.3 token for token, use `x*x` for `**2`, double literals for `2.0`, `-0.5`. Compile with `-ffp-contract=off`, no `-ffast-math`.
4. Integer mode numbers: `(double)(m*m)`, `(double)(m*n)`, `(double)(n*n)` (Fortran INTEGER arithmetic then converted).
5. Axis and edge BC steps: reproduce the exact `get_element -> MATMUL -> overwrite rows -> set_element` including the discarded out-of-band entries. MATMUL loop order: `C(i,j) = sum_k R(i,k)*P(k,j)`, k ascending, start sum at 0 (gfortran inline matmul for small sizes; verify with the dump points whether the reference was built with `-ffp-contract`).
6. `D_buf` zeroing and AllReduce: single rank only at first.
7. Rebuild on every force evaluation that follows an accepted step (section 1).
8. Free boundary: make `DX1_nn/DX2_nn` a serial sum for determinism, accept a ulp difference to OpenMP builds with >1 threads.
9. Error handling: `info != 0` from DGBTRF aborts (`U(info,info)` exactly zero).

## 9. Dump points (`file:line, routine, variable, shape`)

All arrays are Fortran column-major, 1-based; "after" means directly after the stated statement.
| # | file:line | routine | variable | shape |
|---|---|---|---|---|
| 1 | EF:1143 (before) / 1241 (after) | BuildPrecond | `smn_IP` (scalar, EF:1144) | scalar |
| 2 | EF:1161-1163 (after) | BuildPrecond | `DX1_nn, DX2_nn` (FreeBoundary only) | scalars |
| 3 | EF:1236 (after loop_1, before AllReduce) | BuildPrecond | `D_buf(nGP_str:nGP_end,1:13)` | (nGP_end-nGP_str+1, 13) |
| 4 | EF:1241 (after AllReduce) | BuildPrecond | `D_buf(1:nGP,1:13)` (this equals the reference to compare with) | (nGP,13) |
| 5 | EF:~1267-1271 (after, per mode) | BuildPrecond | `D_mn(1:nGP)` for chosen `iMode` (X1; also X2 ~1350, LA ~1430) | (nGP) |
| 6 | EF:~1291 (after element loop, before BC) | BuildPrecond | `precond_X1(iMode)%q` (assembled, unfactorised, no BC rows) | (3*deg+1, nBase) |
| 7 | EF:~1292 | BuildPrecond | `Precond_b_X1(iMode)` (FreeBoundary) | scalar |
| 8 | EF:~1308 (after axis set_element) | BuildPrecond | `P_BCaxis` | (deg+1, 2*deg+1) |
| 9 | EF:~1325 (after edge set_element) | BuildPrecond | `P_BCedge` | (deg+1, 2*deg+1), indices nBase-deg:nBase, nBase-2deg:nBase |
| 10 | EF:1327 (after SELECT X1) / 1412 (X2) / 1491 (LA) | BuildPrecond | `precond_V(iMode)%q` final, pre-factor | (3*deg+1, nBase) |
| 11 | EF:1504 / 1516 / 1528 (after factorize loops) | BuildPrecond | `precond_V(iMode)%q`, `%ipiv` | (3*deg+1,nBase), (nBase) |
| 12 | EF:~885 (before ApplyPrecond loop) | EvalForce | `F_MHD3D%X1(1:nBase,1:modes)` after `applyBCtoRHS` (also X2 ~936, LA ~988) | (nBase,modes) |
| 13 | EF:~895 (after ApplyPrecond loop) | EvalForce | `F_MHD3D%X1(:,:)` preconditioned (X2 ~946, LA ~1006) | (nBase,modes) |
| 14 | MIN:535 | MinimizeMHD3D_descent | `vars%Fnorm(1:3)` (norm of preconditioned force) | (3) |
Recommended: modes to dump = m=n=0, one with m=1 (axis type Dirichlet), one with m>=deg+1 (largest axis nD), one n!=0, and the last mode; per iteration 0 and iteration 1 (build is repeated every accepted iteration).

## 10. Open questions

1. **Compiler flags of the reference build** (FMA contraction, `-O` level, `-ffast-math`, `-fexternal-blas`, `-march`): not found in the pinned upstream CMake files (`grep` for these flags returned nothing in `upstream/CMakeLists.txt`; they come from the top-level/preset). With FMA enabled the 13 SUMs and the assembly SUM change at the ulp level, and the C port should reproduce the same contraction.
2. **LAPACK implementation** used by the reference (reference LAPACK, OpenBLAS, MKL). DGBTRF/DGBTRS rounding depends on it (OpenBLAS has its own optimized DGER/DTBSV).
3. **Row/column bounds of the BC step in tiny problems**: `P_BCedge(nBase-deg:nBase, nBase-2*deg:nBase)` with `nBase<2*deg+1` makes the lower column bound <=0 while the copy uses `MAX(1,nBase-2*deg)`; behaviour for `E` very small (nElems=1, disc type, `nBase=deg+1`) is not analysed.
4. **`nDOF_BC` and `R_axis` exact shapes** for each `tBC` (negative = m-dependent): taken from design_sbase_sgrid.md 4.8; the discarding of out-of-band MATMUL results should be verified by dump #8.
5. **Line numbers** marked `~` are +-1.
6. **MPI**: with R>1 ranks, `D_buf` AllReduce and the `modes_str:modes_end` slicing apply; `Precond_b_*` are only filled for the local mode slice. Not needed for the single-process port.
7. **Is a diagonal-only check** (m=n=0 mode with LA excluded) triggered? `zero_odd_even==MN_ZERO` branch for LA (unit matrix) only if LA base includes (0,0); M3:1122-1124 suggests it can exist; the C port should keep the branch.
8. `PrecondType` values other than 1 and <=0 are not distinguished in the code; confirm with the user inputs that only 1 is used.

