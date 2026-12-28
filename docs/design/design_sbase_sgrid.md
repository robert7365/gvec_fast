# Design note: radial basis (sgrid, sbase, bsplines, basis1d, radial parts of base)

Upstream commit: `525f6491235dcfa08af5844019704edd77861cb5` (`gvec_c/upstream/COMMIT`).
All paths below are relative to `gvec_c/upstream/src/`. Line numbers refer to that commit.
Fortran snippets are quoted only where the exact expression matters.

Files read completely:
`grid/sgrid.F90`, `base/sbase.F90` (the test routine `sBase_test`, line 1412 to the end, was skimmed only),
`base/basis1d.F90`, `base/base.F90`, `base/bsplines/sll_m_bsplines.F90`, `sll_m_bsplines_base.F90`,
`sll_m_bsplines_non_uniform.F90`, `sll_m_spline_interpolator_1d.F90`, `sll_m_spline_matrix.F90`,
`sll_m_spline_matrix_banded.F90`, `sll_m_spline_matrix_dense.F90`, `sll_assert.h`, `globals/linalg.F90`,
and the call sites in `functionals/mhd3d/mhd3d.F90`, `mhd3d_evalfunc.F90`, `readstate/readstate.F90`.

Not used by sbase/sgrid and therefore not covered: `sll_m_bsplines_uniform.F90` (sbase always passes `breaks=`, so only
the non-uniform class is ever created), `sll_m_spline_1d.F90`, `base/cubic_spline.F90` (used only by VMEC/profile code through
`interpolate_cubic_spline`; it reuses `sll_s_bsplines_new` and the banded matrix, so those parts of this note apply to it too),
`sll_m_errors.F90`, `sll_m_assert.F90`.

---------------------------------------------------------------------------------------------------------------------------------

## 1. Purpose and where it is used

`t_sgrid` is the 1D radial grid on s in [0,1] (element boundaries). `t_sbase` is the radial finite-element basis on that grid:
either a clamped B-spline of degree `deg` with continuity `deg-1` (type `t_sbase_spl`) or a discontinuous nodal polynomial basis
per element (type `t_sbase_disc`, continuity -1). It supplies Gauss points/weights, basis values at the Gauss points,
interpolation points, the mass matrix, and the strong boundary conditions at axis and edge.
`t_base` (`base/base.F90`) is `sbase` (component `s`) times `fbase` (component `f`).

Callers (counts from a grep of `%s%<member>` / `sgrid%<member>` per file):

| Caller | What it uses |
|---|---|
| `functionals/mhd3d/mhd3d.F90` | `sgrid%init` (l.256-269), `base_new` (l.271-273), `s_IP`, `initDOF`, `applyBCtoDOF` (init of solution, l.1084-1127), BC type tables `X1_BC_type`, `X2_BC_type`, `LA_BC_type` (l.314-365) |
| `functionals/mhd3d/mhd3d_evalfunc.F90` | `s_GP`, `w_GP`, `base_offset`, `base_GP`, `base_ds_GP` (force assembly l.685-697, 774-786, 826-837, precond l.1265-1480), `applyBCtoRHS` (l.880, 931, 983), `applyBCtoDOF` (`ApplyBC_Fstrong`, l.1052-1099), `nDOF_BC`, `R_axis`, `R_edge`, `A_axis`, `A_edge` (precond BC rows, l.1294-1481), `mass%solve_inplace` (LA, no-precond path, l.1002) |
| `functionals/mhd3d/lambda_solve.F90` | `evalDOF_s` |
| `functionals/mhd3d/mhd3d_visu.F90` | `evalDOF_s`, `evalDOF2D_s`, `sgrid%nElems/sp/ds/find_elem` |
| `base/base.F90` | `sbase_new`, `base_evalDOF` (l.~190), `base_evalDOF_all`, `base_evalDOF_x`, `base_change_base` |
| `readstate/readstate.F90` | `sgrid_r%init(nElems_r,grid_type_r,sp_r)` (l.169), `sbase_new(sbase_prof,...)` (l.176), `initDOF` on profiles (l.~190+) |
| `transform_sfl/*`, `gvec_to_*`, `pygvec/state.F90`, `restart/restart.F90` | `evalDOF2D_s`, `evalDOF_s`, `s_IP`, `initDOF`, `applyBCtoDOF`, `sgrid%nElems/sp`, `s_GP`, `w_GP` (not needed for the first port) |

For the first C port the relevant callers are `mhd3d*`, `base`, `readstate` (if restarts are read) and `pygvec/state.F90`
(`get_sgrid_nelems`, `get_sgrid_positions`, `s_GP`, `w_GP`, `s_IP`, `evalDOF2D_s`).

---------------------------------------------------------------------------------------------------------------------------------

## 2. Data structures

`wp` = `selected_real_kind(15,307)` = IEEE double (`globals/globals.F90:30`). `PI = ACOS(-1.0_wp)` (`globals.F90:34`).
In the notation below `a(lo:hi,...)` shows the Fortran bounds.

### 2.1 `t_sgrid` (`grid/sgrid.F90:23-43`)

| Field | Shape / type | Meaning | Set when |
|---|---|---|---|
| `initialized` | logical | | init/free |
| `nElems` | integer | number of radial elements | init |
| `nElems_str, nElems_end` | integer | local element range for MPI. Serial: 1 and nElems | init (l.85-92) |
| `offset_elem` | `(0:nRanks)` int | `offset_elem(0)=0`, `offset_elem(r+1)=(nElems*(r+1))/nRanks` (integer division) | init |
| `grid_type` | integer | -1 custom, 0 uniform, 1 sqrt_s, 2 s2, 3 bump, 4 bump_edge (`defines.FPP:107-112`) | init |
| `sp` | `(0:nElems)` real | element boundaries, `sp(0)=0`, `sp(nElems)=1` | init |
| `ds` | `(1:nElems)` real | `ds(i)=sp(i)-sp(i-1)` | init |

All fields are set once in `sGrid_init`. Nothing is modified per call.

### 2.2 `c_sbase` / `t_sbase` / `t_sbase_disc` / `t_sbase_spl` (`base/sbase.F90:33-243`)

Inheritance: `c_sbase` (abstract) <- `t_sbase` <- `t_sbase_disc`, `t_sbase_spl`. `sbase_new` allocates one of the two leaf types.

`c_sbase` fields (l.33-47):

| Field | Meaning |
|---|---|
| `deg` | polynomial degree |
| `degGP` | `degGP+1` Gauss points per element, requires `degGP >= deg` |
| `continuity` | `-1` (discontinuous) or `deg-1` (full spline) |
| `nGP` | `(degGP+1)*nElems` |
| `nGP_str, nGP_end` | MPI range: `(degGP+1)*(nElems_str-1)+1`, `(degGP+1)*nElems_end`. Serial: 1, nGP |
| `nbase` | number of DOF: disc `(deg+1)*nElems`, spline `nElems+deg` |
| `mass` | `CLASS(sll_c_spline_matrix)`, here always `sll_t_spline_matrix_banded` with n=nBase, kl=ku=deg |

`t_sbase` fields (l.170-232). Shapes are those allocated in `sbase_alloc` (l.709-774). Everything is allocated and zeroed there,
except `AR_Axis`, `AR_Edge` (not initialised, see section 10) and `s_IP` (allocated in `sBase_init` for disc, by the
interpolator for spline).

| Field | Fortran shape | Meaning | Set |
|---|---|---|---|
| `initialized` | logical | | init |
| `grid` | `CLASS(t_sgrid),POINTER` | pointer to the grid, not owned | init |
| `xi_GP` | `(0:degGP)` | Gauss points on [-1,1] | init |
| `w_GPloc` | `(0:degGP)` | Gauss weights on [-1,1] (sum 2) | init |
| `w_GP` | `(1:(degGP+1)*nElems)` | global weights, `0.5*w_GPloc*ds(iElem)` | init |
| `s_GP` | `(1:(degGP+1)*nElems)` | global Gauss point positions in [0,1] | init |
| `s_IP` | `(1:nBase)` | interpolation points for `initDOF` | init |
| `base_offset` | `(1:nElems)` int | index of first nonzero global basis function in element `iElem`; `iBase = base_offset(iElem)+j, j=0..deg`. Disc: `1+(deg+1)*(iElem-1)`. Spline: `iElem` (jmin from `eval_basis`) | init |
| `base_GP` | `(0:degGP,0:deg,1:nElems)` | basis function `j` at Gauss point `k` of element `e` | init |
| `base_ds_GP` | `(0:degGP,0:deg,1:nElems)` | `d/ds` of the same (global s, not xi) | init |
| `base_dsAxis` | `(0:deg,1:deg+1)` | row `k`: k-th s-derivative at s=0 of global basis functions 1..deg+1 | init |
| `base_dsEdge` | `(0:deg,nBase-deg:nBase)` | k-th s-derivative at s=1 of global basis functions nBase-deg..nBase | init |
| `nDOF_BC` | `(-(deg+1):6)` int | number of DOF constrained by BC type `iBC` (6 = `NBC_TYPES`) | init |
| `A_Axis`, `invA_Axis`, `R_Axis`, `AR_Axis` | `(1:deg+1,1:deg+1,-(deg+1):6)` | axis BC matrices (section 4.8) | init |
| `A_Edge`, `invA_Edge`, `R_Edge`, `AR_Edge` | `(nBase-deg:nBase,nBase-deg:nBase,1:6)` | edge BC matrices | init |

`t_sbase_disc` adds (l.233-238): `xiIP(0:deg)` (element-local interpolation points on [-1,1], Chebyshev-Gauss-Lobatto), `wbaryIP(0:deg)` (barycentric weights),
`DmatIP(0:deg,0:deg)` (nodal derivative matrix, `DmatIP(i,j) = l_j'(xiIP(i))`).

`t_sbase_spl` adds (l.239-243): `bspl` (`CLASS(sll_c_bsplines)`, always `sll_t_bsplines_non_uniform` here) and `Interpol` (`sll_t_spline_interpolator_1d`).

BC type numbering (`defines.FPP:93-104`): `NBC_TYPES=6`; 1 OPEN, 2 NEUMANN, 3 DIRICHLET, 4 SYMM, 5 SYMMZERO, 6 ANTISYMM;
`BC_AXIS=1`, `BC_EDGE=2` index into the `BC_Type(2)` argument. Index `-m` (m = 0..deg+1) is the m-dependent axis BC (index 0 for m=0).

### 2.3 B-spline object `sll_t_bsplines_non_uniform` (`bsplines/sll_m_bsplines_base.F90:27-47`)

| Field | Value for sbase |
|---|---|
| `degree` | `deg` |
| `periodic` | `.FALSE.` |
| `uniform` | `.FALSE.` |
| `ncells` | `nElems` |
| `nbasis` | `ncells+degree` (= `nBase`) |
| `offset` | 0 (non-periodic) |
| `xmin, xmax` | `breaks(1)`, `breaks(ncells+1)` = `sp(0)`, `sp(nElems)` |
| `knots` | `(1-degree:ncells+1+degree)`, see 4.4 |

`breaks` is `sgrid%sp(0:nElems)` passed to a dummy argument `breaks(:)`, so inside the library it is 1-based: `breaks(i) = sp(i-1)`.

### 2.4 Interpolator `sll_t_spline_interpolator_1d` (`sll_m_spline_interpolator_1d.F90:46-60`)

Private fields: `bspl` (pointer), `bc_xmin=bc_xmax=sll_p_greville=12`, `nbc_xmin=nbc_xmax=0`, `odd=modulo(deg,2)`, `dx=(xmax-xmin)/ncells`
(only used by Hermite, not used here), `tau(1:nbasis)` interpolation points, `matrix` (banded, kl,ku, n=nbasis).
No matrix is created when `deg==1`.

### 2.5 Banded matrix `sll_t_spline_matrix_banded` (`sll_m_spline_matrix_banded.F90:31-40`)

`n, kl, ku`, `factorized`, `ipiv(1:n)` (int32), `q(1:2*kl+ku+1, 1:n)` in LAPACK band storage for `DGBTRF`
(layout in section 4.9).

---------------------------------------------------------------------------------------------------------------------------------

## 3. Parameters read from the parameter file

All read in `functionals/mhd3d/mhd3d.F90` (`GETINT` etc. from `readintools`). The radial modules themselves read nothing.

| Name | Type | Default | Use | Line |
|---|---|---|---|---|
| `sgrid_nElems` | int | none (required unless custom grid) | `nElems` of `sgrid%init` | 261 |
| `sgrid_grid_type` | int | 0 | grid type (-1 custom, 0 uniform, 1 sqrt_s, 2 s2, 3 bump, 4 bump_edge) | 256 |
| `sgrid_rho` | real array (alloc) | none, read only if `grid_type==-1` | `sp_in`; `nElems = size-1` | 265 |
| `X1X2_deg` | int | none | `deg` of X1 and X2 | 223 |
| `X1X2_continuity` | int | `X1X2_deg-1` | `-1` or `deg-1` | 224 |
| `LA_deg` | int | none | `deg` of LA | 231 |
| `LA_continuity` | int | `LA_deg-1` | | 232 |
| `degGP` | int | `MAX(X1X2_deg,LA_deg)+2` | Gauss points per element = `degGP+1` for all three bases | 257 |
| `X1X2_BCtype_axis_mn_zero`, `_m_zero`, `_m_odd_first`, `_m_odd`, `_m_even` | int | 0 | axis BC type per mode class (`zero_odd_even`); 0 means automatic m-dependent | 306-310 |
| `LA_BCtype_axis_mn_zero`, ... (5 names, same suffixes) | int | 0 | same for LA | 350-354 |

Mapping to BC types per mode (not parameters): `X1_BC_type(BC_EDGE,:)=BC_TYPE_DIRICHLET` (l.316), `X2` likewise (l.334),
`LA_BC_type(BC_EDGE,:)=BC_TYPE_OPEN` (l.358). Axis: `BC_type(BC_AXIS,iMode)=BCtype_axis(zero_odd_even(iMode))`; if that is 0 then
`BC_type(BC_AXIS,iMode) = -1*MIN(deg+1, Xmn(1,iMode))` (X1: l.319-321, X2: l.337-339, LA: l.360-362), where `Xmn(1,iMode)=m`.
So m=0 maps to index 0, m=1 to -1, and every m >= deg+1 to `-(deg+1)`.

Readstate path: `nElems_r`, `grid_type_r`, `sp_r`, `X1_deg_r`, `X1_cont_r`, `degGP_r` come from the restart file, not from the parameter file.

---------------------------------------------------------------------------------------------------------------------------------

## 4. Algorithms, routine by routine

### 4.1 `sGrid_init(sf, nElems_in, grid_type_in, sp_in)` (sgrid.F90:56-149)

Steps:
1. If already initialised: free first (l.~70).
2. `nElems=nElems_in`. MPI split: `offset_elem(0)=0; offset_elem(r+1) = (nElems_in*(r+1))/nRanks` (integer, l.85-87). `nElems_str = offset_elem(myRank)+1`, `nElems_end = offset_elem(myRank+1)`. Abort if the range is empty. Serial build: 1 and `nElems`.
3. Allocate `sp(0:nElems)`, `ds(1:nElems)`.
4. If `sp_in` present: check `SIZE(sp_in)==nElems+1`, `|sp_in(0)| <= EPSILON(1.0_wp)`, `|sp_in(nElems)-1| <= EPSILON(1.0_wp)` (abort otherwise), then `sp=sp_in` (copied as given, not renormalised).
5. Else: `sp(i) = REAL(i,wp)/REAL(nElems,wp)` for i=0..nElems, then transform by `grid_type` (l.118-132):

| type | formula (elementwise on the uniform `sp`) |
|---|---|
| 0 UNIFORM | none |
| 1 SQRT_S | `SQRT(sp)` |
| 2 S2 | `sp*sp` |
| 3 BUMP | `sp - 0.05_wp*SIN(PI*2.0_wp*sp)`, evaluated as `sp - 0.05*sin((PI*2)*sp)` |
| 4 BUMP_EDGE | `(sp - 0.75_wp*((sp-0.4_wp)**3 + 0.4_wp**3)) / (1.0_wp - 0.75_wp*((1.0_wp-0.4_wp)**3 + 0.4**3))` |
| other | abort |

   Caution for type 4 (l.129): the last term of the denominator is `0.4**3` with the literal `0.4` in **default (single) precision**,
   while the numerator uses `0.4_wp**3`. The single-precision cube is promoted to double when it is added. Consequence: the
   denominator differs from the exact value by about 2e-9 relative, so `sp(nElems)` is about 1+2.7e-9, not exactly 1 (my estimate,
   to be confirmed by a dump). The C port must reproduce this by using `(double)(0.4f*0.4f*0.4f)` or whatever the Fortran compiler
   folds (single-precision rounding of the cube: either rounded once from the exact cube or after each multiplication; check
   against a dump of `sp`). `x**3` for double `x` is compiled as `x*x*x` evaluated `(x*x)*x`.
6. `ds(i) = sp(i)-sp(i-1)`, i=1..nElems.
7. `initialized=.TRUE.`; unless `test_called`, run `sGrid_test` (only if `testlevel>0`, no side effects on data).

### 4.2 `sGrid_find_elem(sf, x)` (sgrid.F90:248-309)

Returns the element index (1..nElems) containing `x`:
```
iElem = 1 ; xloc = MIN(1, MAX(0, x))
if xloc < sp(0)+ds(1)            -> return 1
if xloc >= sp(nElems)-ds(nElems) -> return nElems
select grid_type
  UNIFORM: iElem = CEILING(xloc*nElems)        ! nElems converted to real
  S2     : iElem = CEILING(SQRT(xloc)*nElems)
  SQRT_S : iElem = CEILING((xloc**2)*nElems)
  (others, incl. custom, bump, bump_edge): bisection
bisection: low=1; high=nElems-1; iElem=(low+high)/2+1
  while xloc < sp(iElem-1) or xloc >= sp(iElem):
      if xloc < sp(iElem-1): high=iElem-1 else low=iElem
      iElem=(low+high)/2+1          ! integer division
```
Note the two different tie conventions: for the CEILING branches, a point exactly on `sp(i)` returns i (left element, if the product is
exact); for the bisection a point exactly on `sp(i)` returns i+1 (right element). Floating-point rounding of `xloc*nElems` can shift a
point near a boundary by one element. Copy the arithmetic literally. `find_elem` is used by `sbase_eval` for the disc type only
(and for spline when `deriv>deg`).

### 4.3 `LegendreGaussNodesAndWeights(N, xGP(0:N), wGP(0:N))` (basis1d.F90:323-389)

Called with `N=degGP` (sbase.F90:373). Nodes are on [-1,1], ascending. Weights sum to 2. Gauss-Legendre with N+1 points, Newton iteration on the
**normalised** Legendre polynomial `L_{N+1}`.

```
N==0: xGP=0, wGP=2.
N==1: xGP(0)=-sqrt(1/3), xGP(1)=+sqrt(1/3) (computed as -sqrt(1.0_wp/3.0_wp) and its negative), wGP=1.
N>=2:
  cheb_tmp = 2.0*ATAN(1.0)/REAL(N+1)                       ! "pi/(2N+2)"
  for iGP = 0 .. (N+1)/2-1          (integer division):     ! left half only
     x = -COS(cheb_tmp*REAL(2*iGP+1))                        ! initial guess
     for iter = 0..10:                                       ! nIter=10
         call LegendrePolynomialAndDerivative(N+1, x, L, Lder)
         dx = -L/Lder ; x = x + dx
         if |dx| < 1.0E-15*|x| exit                          ! Tol=1.E-15, tested AFTER the update
     if iter > 10 -> abort
     call LegendrePolynomialAndDerivative(N+1, x, L, Lder)   ! recomputed at converged x
     xGP(iGP)=x ; xGP(N-iGP) = -x
     wGP(iGP) = REAL(2*N+3) / ((1 - x*x) * Lder*Lder) ; wGP(N-iGP)=wGP(iGP)
  if N even: xGP(N/2)=0; call LegendrePolynomialAndDerivative(N+1,0,L,Lder); wGP(N/2)=REAL(2*N+3)/(Lder*Lder)
```
`LegendrePolynomialAndDerivative(M, x, L, Lder)` (l.179-216):
```
M==0: L=1, Lder=0 ; M==1: L=x, Lder=1
else: Lm2=1, Lm1=x, Dm2=0, Dm1=1
  for i=2..M:
     L    = (REAL(2*i-1)*x*Lm1 - REAL(i-1)*Lm2)/REAL(i)       ! ((2i-1)*x)*Lm1 - (i-1)*Lm2, then /i
     Lder = Dm2 + REAL(2*i-1)*Lm1
     Lm2=Lm1; Lm1=L; Dm2=Dm1; Dm1=Lder
L    = L   *SQRT(REAL(M)+0.5)        ! normalisation: applied after the recursion, to both
Lder = Lder*SQRT(REAL(M)+0.5)
```
Because both `L` and `Lder` are scaled, the Newton step `dx=-L/Lder` carries the scaling rounding; copy the scaling exactly.
The weight formula uses the scaled `Lder` (`(2N+3)/2 = M+0.5` with M=N+1), which equals the textbook `2/((1-x^2) P'^2)`.
Note that `nIter` and `Tol` are initialised local variables (implicit SAVE, never modified).

### 4.4 Knot vector, `sll_t_bsplines_non_uniform%init` (sll_m_bsplines_non_uniform.F90:~53-100)

Input `breaks(1:ncells+1)`, `degree`. `npoints=ncells+1`. Allocate `knots(1-degree : npoints+degree)`.
`knots(i)=breaks(i)` for i=1..npoints. Non-periodic (open/clamped): `knots(1-i)=breaks(1)` and `knots(npoints+i)=breaks(npoints)` for i=1..degree.
So the knot vector has degree+1 repeated knots at each end, interior knots simple. `nbasis=ncells+degree`.
`sll_s_bsplines_new` (sll_m_bsplines.F90:~35-95) only dispatches; with `breaks` present it creates the non-uniform type
(assertions are compiled out unless `DEBUG` is defined, `sll_assert.h:34-39`).

### 4.5 B-spline evaluation (sll_m_bsplines_non_uniform.F90)

`find_cell(x)` (l.119-150), `knots(1..npoints)` = `breaks`:
```
if x > knots(npoints): return ncells ; if x < knots(1): return 1
if x == knots(1): return 1 ; if x == knots(npoints): return ncells
low=1; high=npoints; icell=(low+high)/2
while x < knots(icell) or x >= knots(icell+1):
    if x < knots(icell): high=icell else low=icell
    icell=(low+high)/2
```
So a point exactly on an interior breakpoint belongs to the right cell (`x >= knots(icell+1)` moves right), x=1 belongs to the last cell.

`eval_basis(x, values(0:deg), jmin)` (l.~165-215): `icell=find_cell(x)`, `jmin=icell-offset=icell`. Cox-de Boor (NURBS book A2.2):
```
values(0)=1
for j=1..deg:
   left(j)  = x - knots(icell+1-j)
   right(j) = knots(icell+j) - x
   saved = 0
   for r=0..j-1:
      temp      = values(r)/(right(r+1)+left(j-r))
      values(r) = saved + right(r+1)*temp
      saved     = left(j-r)*temp
   values(j) = saved
```
Result: `values(k) = B_{jmin+k}(x)`, k=0..deg (global index 1-based).

`eval_deriv(x, derivs(0:deg), jmin)` (l.~225-290): first derivative of the same functions. Computes the degree `deg-1` basis in the same loop (`j=1..deg-1`, identical recurrence on `derivs`), then
```
saved = REAL(deg)*derivs(0)/(knots(icell+1)-knots(icell+1-deg)) ; derivs(0) = -saved
for j=1..deg-1:  temp=saved ; saved = REAL(deg)*derivs(j)/(knots(icell+j+1)-knots(icell+j+1-deg)) ; derivs(j)=temp-saved
derivs(deg) = saved
```
Note `REAL(deg)*derivs(j)` is multiplied first and then divided (left to right). For `deg==1` the first loop is empty and `derivs(0)=1` is used, which gives the correct piecewise-constant derivative.

`eval_basis_and_n_derivs(x, n, derivs(0:n,0:deg), jmin)` (l.~310-410, NURBS book A2.3 with the saved inverse differences of 21.08.2017):
```
ndu(0,0)=1
for j=1..deg:
   left(j)=x-knots(icell+1-j) ; right(j)=knots(icell+j)-x ; saved=0
   for r=0..j-1:
      ndu(j,r) = 1/(right(r+1)+left(j-r))              ! lower triangle holds INVERSE knot differences
      temp     = ndu(r,j-1)*ndu(j,r)
      ndu(r,j) = saved + right(r+1)*temp
      saved    = left(j-r)*temp
   ndu(j,j)=saved
derivs(0,:) = ndu(:,deg)
for r=0..deg:
   s1=0; s2=1; a(0,0)=1
   for k=1..n:
      d=0 ; rk=r-k ; pk=deg-k
      if r>=k: a(s2,0)=a(s1,0)*ndu(pk+1,rk) ; d=a(s2,0)*ndu(rk,pk)
      j1 = (rk>-1) ? 1 : -rk
      j2 = (r-1<=pk) ? k-1 : deg-r
      for j=j1..j2: a(s2,j)=(a(s1,j)-a(s1,j-1))*ndu(pk+1,rk+j) ; d = d + a(s2,j)*ndu(rk+j,pk)
      if r<=pk: a(s2,k) = -a(s1,k-1)*ndu(pk+1,r) ; d = d + a(s2,k)*ndu(r,pk)
      derivs(k,r)=d ; swap s1,s2
r=deg
for k=1..n:  derivs(k,:) = derivs(k,:)*r ; r = r*(deg-k)       ! r is an INTEGER
```
This routine multiplies by the inverse knot difference, whereas `eval_basis` divides. The two give slightly different roundings for the value row
(`derivs(0,:)` here vs `eval_basis`). Use the right one in each place: Gauss-point values use `eval_basis`/`eval_deriv`; axis/edge derivative rows use `eval_basis_and_n_derivs`;
`sbase_eval` uses `eval_basis` for `deriv==0` and `eval_basis_and_n_derivs` for `1<=deriv<=deg`.
Arrays `a(0:1,0:deg)` and `ndu(0:deg,0:deg)` are local, `a` is only partially assigned (never read before written within the index ranges used).

### 4.6 `sBase_init(sf, deg_in, continuity_in, grid_in, degGP_in)` (sbase.F90:291-702)

`sBase_new` (l.255-284): allocates `t_sbase_disc` if `continuity_in==-1` (checked first, so `deg=0, cont=-1` is disc), else `t_sbase_spl` if `continuity_in==deg_in-1`, else abort; then calls `init`.

Steps (serial build):
1. Abort if already initialised; abort if `degGP_in < deg_in` (message says ">", test is `.LT.`, l.331-333); type vs continuity consistency check (l.334-345).
2. `sf%grid => grid_in` (pointer assignment, no copy). `nGP=(degGP+1)*nElems`; `nGP_str/end` as in 2.2.
3. `nBase = (deg+1)*nElems` (disc) or `nElems+deg` (spline) (l.361-363). `sbase_alloc` (l.370) zero-initialises everything and sets `A_*`, `invA_*`, `R_*` to identity for every BC index, including the negative ones (l.755-763).
4. Gauss rule: `LegendreGaussNodesAndWeights(degGP, xi_GP, w_GPloc)` (l.373). Then for iElem=1..nElems (l.376-377):
   `w_GP(1+(degGP+1)*(iElem-1) : (degGP+1)*iElem) = 0.5*w_GPloc(:)*ds(iElem)` evaluated `(0.5*w_GPloc)*ds`,
   `s_GP(same range) = sp(iElem-1) + 0.5*(xi_GP(:)+1.0)*ds(iElem)` evaluated `sp + ((0.5*(xi+1))*ds)`.
5. Type specific part, 4.6.1 or 4.6.2.
6. Mass matrix, 4.7.
7. BC matrices, 4.8.
8. `initialized=.TRUE.`; if not `test_called`: `sBase_test` (testlevel dependent; builds additional `sbase` objects, no persistent state).

#### 4.6.1 Discontinuous type (l.381-431)

- `deg==0` (l.382-396): `xiIP(0)=0`, `BarycentricWeights(0,...)`, `DmatIP=0`; for each element: `base_offset=1+(0+1)*(iElem-1)=iElem`, `base_GP(0:degGP,0,iElem)=1`, `base_ds_GP=0`; `base_dsAxis(0,1)=1`, `base_dsEdge(0,nBase)=1`. Higher derivative rows stay 0 (only row 0 exists for deg=0).
- `deg>=1` (l.397-423):
  1. `xiIP(i) = -COS(REAL(i)/REAL(deg)*PI)`, i=0..deg: ascending Chebyshev-Gauss-Lobatto points, `xiIP(0)=-1`, `xiIP(deg)=+1` (the cos is evaluated for `i/deg*PI`, not `i*PI/deg`). Note `-COS(PI)` is `1.0` and `-COS(0)` is `-1.0` exactly, but interior values are rounded results of `cos`.
  2. `BarycentricWeights(deg, xiIP, wBaryIP)` (l.504-523): `w(:)=1; for iGP=1..N: for jGP=0..iGP-1: w(jGP)*=(x(jGP)-x(iGP)); w(iGP)*=(x(iGP)-x(jGP))`; finally `w(:)=1/w(:)`.
  3. `InitializeVandermonde(deg, degGP, wBaryIP, xiIP, xi_GP, VdmGP)` with `VdmGP(0:degGP,0:deg)`: row `iXi` = `LagrangeInterpolationPolys(xi_GP(iXi), deg, xiIP, wBary, VdmGP(iXi,:))` (l.656-691): `L(i)=0`, and if `ALMOSTEQUAL(x,xGP(i))` set `L(i)=1` and flag; if flagged return (unit vector). Else `L(i)=wBary(i)/(x-xGP(i))`, `DummySum` accumulated in i ascending, then `L(i)=L(i)/DummySum`. `ALMOSTEQUAL` (l.597-614): if `x==0` or `y==0`: `|x-y| <= 2*EPSILON`; else `|x-y| <= EPS*|x|` and `|x-y| <= EPS*|y|` with `EPS=EPSILON(1.0_wp)` (`PP_RealTolerance`, l.88).
  4. `MthPolynomialDerivativeMatrix(deg, xiIP, 1, DmatIP)` (l.557-589), which for `deriv=1` equals `PolynomialDerivativeMatrix` (l.529-550): `D=0; for iLagrange=0..N (outer): for iGP=0..N (inner): if iLagrange!=iGP: D(iGP,iLagrange)=wBary(iLagrange)/(wBary(iGP)*(x(iGP)-x(iLagrange))); D(iGP,iGP) = D(iGP,iGP) - D(iGP,iLagrange)`. The diagonal is accumulated in `iLagrange` order.
  5. Per element: `base_offset=1+(deg+1)*(iElem-1)`; `base_GP(0:degGP,0:deg,iElem)=VdmGP`; `base_ds_GP(...,iElem) = MATMUL(VdmGP,DmatIP)*(2.0_wp/ds(iElem))`. The scalar `2/ds(iElem)` is computed first and then multiplies every element (it is not `x/(0.5*ds)`).
  6. Axis/edge rows (l.410-423): `base_dsAxis(0,1)=1`, `base_dsAxis(0,2:deg+1)=0`; `base_dsEdge(0,nBase-deg:nBase-1)=0`, `base_dsEdge(0,nBase)=1`.
     `base_dsAxis(1,1:deg+1) = DmatIP(0,:)*(2.0/ds(1))`, `base_dsEdge(1,nBase-deg:nBase) = DmatIP(deg,:)*(2.0/ds(nElems))`.
     For `i=2..deg`: `base_dsAxis(i,1:deg+1) = MATMUL(TRANSPOSE(DmatIP), base_dsAxis(i-1,:))*(2.0/ds(1))`, edge likewise with `ds(nElems)`.
     (Entry k of the product is `sum_m DmatIP(m,k)*prev(m)`, m ascending.)
  7. Interpolation points (l.427-432): `s_IP(1+(deg+1)*(iElem-1) : (deg+1)*iElem) = sp(iElem-1)+0.5*(xiIP+1)*ds(iElem)` evaluated `sp + ((0.5*(xiIP+1))*ds)`; then force `s_IP(1)=0` and `s_IP(nBase)=1`. Interface points are therefore duplicated (the element-end and the next element-start both at `sp(i)`).
  `s_IP` is allocated here with size `nBase` (l.427), for `deg=0` too (then `xiIP(0)=0`, so `s_IP(i)=sp(i-1)+0.5*ds(i)` = element midpoints, with first and last forced to 0 and 1).

#### 4.6.2 Spline type (l.432-482)

1. `sll_s_bsplines_new(bspl, degree=deg, periodic=.FALSE., xmin=sp(0), xmax=sp(nElems), ncells=nElems, breaks=sp)` (4.4). Abort if `bspl%nBasis != nBase`.
2. For each element, with `j=1+(degGP+1)*(iElem-1)`: for the first Gauss point of the element call `eval_basis(s_GP(j), base_GP(0,0:deg,iElem), imin)`; then for `iGP=1..degGP` `eval_basis(s_GP(j+iGP), base_GP(iGP,0:deg,iElem), jmin)`; abort if any `jmin==-1` (never returned by this class) or `jmin != imin` (Gauss points not in one cell, e.g. if `sp` is not monotone). Same for `eval_deriv` into `base_ds_GP`. `base_offset(iElem)=imin` (= `iElem`, since each element contains its own Gauss points strictly inside).
   Since `s_GP` is computed from `sp(iElem-1)+0.5*(xi+1)*ds`, the end Gauss points lie strictly inside the cell, so there is no tie-breaking issue.
3. `eval_basis_and_n_derivs(sp(0), deg, locbasis(0:deg,0:deg), imin)`: abort if `imin != 1`; `base_dsAxis(0:deg,1:deg+1)=locbasis`. `eval_basis_and_n_derivs(sp(nElems), deg, locbasis, imin)`: abort if `imin != nBase-deg`; `base_dsEdge(0:deg,nBase-deg:nBase)=locbasis`. (`find_cell` returns cell 1 and `ncells` at the ends.)
   The derivative row `k` at the axis has nonzeros only for global functions `1..k+1`.
4. Interpolation: `Interpol%init(bspl, sll_p_greville, sll_p_greville)` (4.9), `Interpol%get_interp_points(s_IP)` (automatic allocation, so `s_IP(1:nBase)`).

### 4.7 Mass matrix (sbase.F90:485-495)

`sll_s_spline_matrix_new(mass, "banded", nBase, deg, deg)` then
```
for iElem = 1..nElems:
  jmin = base_offset(iElem)
  for i = 0..deg:
    for j = 0..deg:
      mass%add_element(jmin+i, jmin+j,  SUM( w_GP(1+(degGP+1)*(iElem-1) : (degGP+1)*iElem) * base_GP(:,i,iElem) * base_GP(:,j,iElem) ))
mass%factorize()
```
- The term in `SUM` is `(w*b_i)*b_j` per Gauss point, summed in ascending Gauss point order starting from 0.
- `add_element` does `q(kl+ku+1+i-j, j) = q(...) + a_ij`; entries shared between neighbouring elements are accumulated in ascending `iElem` order, starting from the 0 initialisation.
- Note `base_GP(:,i,iElem)` is the full range `0:degGP`.
- `factorize` = `DGBTRF(n,n,kl,ku,q,2*kl+ku+1,ipiv,info)`; abort if `info != 0`. The matrix is factorised in place and `factorized=.TRUE.`.
- For disc, `base_offset` makes the matrix block diagonal. Bandwidth `deg` is still declared.
- Use of the mass matrix by callers: only `LA_base%s%mass%solve_inplace(1, F_MHD3D%LA(:,iMode))` when `PrecondType<=0` (mhd3d_evalfunc.F90:1002), i.e. `DGBTRS('N', n, kl, ku, 1, q, 2*kl+ku+1, ipiv, bx, n, info)`.

### 4.8 Strong boundary conditions: A, R, AR, invA (sbase.F90:497-700)

**Meaning.** For a BC set `A x = d` on the first `deg+1` DOF at the axis (last `deg+1` at the edge), with `A = [A_s A_r]` and `A_s` the `nD x nD` block on the
constrained DOF: the BC is imposed by solving for the first `nD` DOF; `R` projects a right-hand side for the same problem; `AR` stacks the BC rows (top `nD` rows of `A`) and the identity-like rows
`R(nD+1:,:)` for the unconstrained DOF so that the LGM solve `AR x = R r` reproduces the old values in the free DOF and satisfies the BC in the constrained ones.

**Step A, per BC type `iBC=1..6` (l.500-596).** Table (nD, `diri` = Dirichlet-like first row, `odd_even`):

| iBC | name | nD | diri | odd_even |
|---|---|---|---|---|
| 1 | OPEN | 0 | not set | not set |
| 2 | NEUMANN | 1 | 0 | 0 |
| 3 | DIRICHLET | 1 | 1 | 0 |
| 4 | SYMM | `(deg+1)/2` | 0 | 0 |
| 5 | SYMMZERO | `1+(deg+1)/2` | 1 | 0 |
| 6 | ANTISYMM | `1+deg/2` | 1 | 1 |

`nDOF_BC(iBC)=nD`. Everything below happens only `IF (nD>0) .AND. (deg>0)`; otherwise `A,R,invA` stay identity and `AR` stays uninitialised (see section 10).

```
if diri==1: BC_derivs(1)=0              ! row 1 of A stays the unit row e_1 (set by sbase_alloc)
for i=diri+1..nD: BC_derivs(i) = 2*(i-diri) - (1-odd_even) ; drv=BC_derivs(i)
   A_Axis(i,:,iBC)          = base_dsAxis(drv,:) / base_dsAxis(drv,i)          ! elementwise divide of row drv (1:deg+1) by the entry at column i
   A_Edge(nBase+1-i,:,iBC)  = base_dsEdge(drv,:) / base_dsEdge(drv,nBase+1-i)
```
Derivative orders obtained: NEUMANN {1}; SYMM {1,3,5,...} (nD of them); SYMMZERO {0,1,3,5,...}; ANTISYMM {0,2,4,...}; DIRICHLET {0}.
Axis rows are `1..nD` (row i, column index 1..deg+1); edge rows are counted from the end: row `nBase+1-i` (so row `nBase` is the Dirichlet or first-derivative row), columns `nBase-deg..nBase`.

*Axis preconditioning (l.535-538):*
```
getLU(nD, TRANSPOSE(A_Axis(1:nD,1:nD,iBC)), PLmat, Umat)       ! no P argument: PLmat = P*L, such that A_s^T = PLmat*Umat
A_Axis(1:nD,1:nD,iBC)       = TRANSPOSE(PLmat)
A_Axis(1:nD,nD+1:deg+1,iBC) = SOLVEMAT(TRANSPOSE(Umat), A_Axis(1:nD,nD+1:deg+1,iBC))    ! old A_r  (uses the ORIGINAL A_r)
```
`getLU` (globals/linalg.F90:161-243): `Atmp=A; DGETRF(dimA,dimA,Atmp,dimA,ipiv,info)`; abort if `info != 0`; `U(i,j)=Atmp(i,j)` for `j>=i` else 0; `L(i,i)=1`, `L(i,j)=Atmp(i,j)` for `j<i`, else 0.
Without `P`: undo the row swaps on L by `for i=dimA..1 (descending): swap rows i and ipiv(i) of L`. Then a check `SUM(ABS(MATMUL(L,U)-A)) > 1e-12*dimA*dimA` aborts.
`SOLVEMAT(A,RHS)`: `Atmp=A; X=RHS; DGETRF(n,n,Atmp,n,ipiv,info)`; abort if `info != 0`; `DGETRS('N',n,nRHS=SIZE(RHS,2),Atmp,n,ipiv,X,n,info)`.

*Edge preconditioning (l.541-548):* Gaussian elimination on the rows `nBase+1-i` without pivoting:
```
for j=1..nD: for i=j+1..nD:
   A_Edge(nBase+1-i,:,iBC) = A_Edge(nBase+1-i,:,iBC) - A_Edge(nBase+1-j,:,iBC)*( A_Edge(nBase+1-i,nBase+1-j,iBC)/A_Edge(nBase+1-j,nBase+1-j,iBC) )
for i=diri+1..nD:  A_Edge(nBase+1-i,:,iBC) = A_Edge(nBase+1-i,:,iBC)/A_Edge(nBase+1-i,nBase+1-i,iBC)
```
The factor (a scalar) is evaluated before the row is updated, and the row operation is applied to all `deg+1` columns.
(The `!! NOT CLEAR HOW TO PRECONDITION A_EDGE WITH LU` comment is in the source, l.~552.)

*R, AR (l.560-575):*
```
R_axis(1:nD,:,iBC)         = 0
R_axis(nD+1:deg+1,1:nD,iBC)= -TRANSPOSE( SOLVEMAT( A_axis(1:nD,1:nD,iBC), A_axis(1:nD,nD+1:deg+1,iBC) ) )     ! (deg+1-nD) x nD
AR_axis(1:nD,:,iBC)        = A_axis(1:nD,:,iBC)
AR_axis(nD+1:deg+1,:,iBC)  = R_axis(nD+1:deg+1,:,iBC)
R_edge(nBase-deg:nBase-nD, nBase+1-nD:nBase, iBC) = -TRANSPOSE( SOLVEMAT( A_edge(nBase+1-nD:nBase,nBase+1-nD:nBase,iBC),
                                                                          A_edge(nBase+1-nD:nBase,nBase-deg:nBase-nD,iBC) ) )
R_edge(nBase+1-nD:nBase,:,iBC) = 0
AR_edge(nBase-deg:nBase-nD,:,iBC) = R_edge(nBase-deg:nBase-nD,:,iBC)
AR_edge(nBase+1-nD:nBase  ,:,iBC) = A_edge(nBase+1-nD:nBase,:,iBC)
invA_axis(:,:,iBC) = INV(A_axis(:,:,iBC)) ; invA_edge(:,:,iBC) = INV(A_edge(:,:,iBC))
```
Entries of `R_axis(nD+1:deg+1,nD+1:deg+1)` remain the identity from `sbase_alloc`; `R_edge(nBase-deg:nBase-nD, nBase-deg:nBase-nD)` too. So `R` has the form
`[0 0; -(A_s^-1 A_r)^T I]` for the axis and `[I -(B_s^-1 B_r)^T; 0 0]` for the edge. `INV` = `DGETRF` + `DGETRI(n,Ainv,n,ipiv,work(n),lwork=n)` (linalg.F90:31-68). `invA_*` is not used by the active BC routine (only by `applyBCtoDOF_STRONG`, which is unused), but is computed.

**Step B, m-dependent axis BC, index `iBC=-m` (l.597-700).**
```
nDOF_BC(0)=nDOF_BC(BC_TYPE_SYMM) ; A_Axis(:,:,0)=A_Axis(:,:,BC_TYPE_SYMM)      ! l.603-604; A is the ALREADY preconditioned matrix of type 4
for m = 1, 3, 5, ... <= deg+1 (odd, l.607-631):  iBC=-m
   nD = 1 + deg/2 + (m-1)/2 ; nDOF_BC(iBC)=nD ; if nD==deg+1 cycle (A stays identity)
   BC_derivs = [0, 1,2,...,m-1, m+1, m+3, m+5, ... <= deg]       ! must contain exactly nD entries, else abort
   for i=2..nD: A_Axis(i,:,iBC) = base_dsAxis(BC_derivs(i),:)/base_dsAxis(BC_derivs(i),i)
for m = 2, 4, 6, ... <= deg+1 (even, l.632-656):  iBC=-m
   nD = 1 + (deg+1)/2 + (m-2)/2 ; same BC_derivs rule, same A rows
for m = 0..deg+1 (l.657-700): iBC=-m ; nD=nDOF_BC(iBC)
   if nD < deg+1:
      same preconditioning of A_axis as in step A (getLU on TRANSPOSE(A_s), A_s=(PLmat)^T, A_r=U^-T A_r)
      R_axis, AR_axis, invA_axis as in step A (no edge part)
   else:  R_axis=0 ; AR_axis=A_axis (identity) ; invA_axis=A_axis
```
Interpretation: m odd = antisymmetric-type condition (value 0, even derivatives 0) plus derivatives 1..m-1 = 0 and then the remaining even ones; m even = symm-zero type plus derivatives 1..m-1 and then the remaining odd ones.
Row 1 is the Dirichlet row (derivative 0) for every m >= 1; m = 0 is the plain SYMM set (odd derivatives 1,3,5.. = 0, no Dirichlet).

Important quirk: for `m=0` the matrix `A_Axis(:,:,0)` is copied from type 4 **after** it has been preconditioned once (step A), and the loop `m=0..deg+1` preconditions it a second time
(`getLU` of `TRANSPOSE` of the already transformed `A_s`). Likewise `R_axis`, `AR_axis`, `invA_axis` for index 0 are recomputed from this twice-processed matrix. The C port must do exactly the same two passes. Other indices (m >= 1) are preconditioned once.
For `deg=0` (disc only): `nDOF_BC(SYMM)=0`, so index 0 has `nD=0 < 1`; `getLU(0,...)`, `SOLVEMAT` and `INV` are then called with zero-size or `1x1` identity matrices. This case is never exercised by the production input (deg=5 or similar) but would need care.

### 4.9 `sBase_applyBCtoDOF_LGM` (l.1310-1355) and `sBase_applyBCtoRHS` (l.1362-1405)

Type-bound names: `applyBCtoDOF => sBase_applyBCtoDOF_LGM`, `applyBCtoRHS => sBase_applyBCtoRHS` (l.226-227). `applyBCtoDOF_STRONG` (l.1254-1301) is not bound anywhere (dead code).

`applyBCtoDOF(DOFs(1:nBase), BC_Type(2), BC_val(2))`, in-place. Axis (`tBCaxis=BC_Type(1)`):
```
OPEN: nothing ; DIRICHLET: DOFs(1)=BC_val(1)
default (NEUMANN, SYMM, SYMMZERO, ANTISYMM, and all index <= 0):
   r(0:deg) = DOFs(1:deg+1)
   r(:)     = MATMUL(R_axis(:,:,tBCaxis), r)
   DOFs(1:deg+1) = SOLVE(AR_axis(:,:,tBCaxis), r)           ! DGETRF + DGETRS on a fresh copy of AR every call
```
Edge (`tBCedge=BC_Type(2)`):
```
OPEN: nothing ; DIRICHLET: DOFs(nBase)=BC_val(2)
default: r = DOFs(nB-deg:nB) ; r = MATMUL(R_edge(:,:,tBCedge), r) ; DOFs(nB-deg:nB) = SOLVE(AR_edge(:,:,tBCedge), r)
```
`BC_val` is only used for the Dirichlet case; for the other types the constraint right-hand side is zero. (The axis is applied first, then the edge.)
`SOLVE(A,RHS)` (linalg.F90:75-112): `Atmp=A; X=RHS; DGETRF(n,n,Atmp,n,ipiv,info)` (abort on info != 0), `DGETRS('N',n,1,Atmp,n,ipiv,X,n,info)`.
If the LU of `AR` is cached in C, the numbers are the same, as long as the same LAPACK routine is used for the factorisation.

`applyBCtoRHS(RHS(1:nBase), BC_Type(2))`, in-place. Axis: OPEN nothing; DIRICHLET `RHS(1)=0`; default `r=RHS(1:deg+1); RHS(1:deg+1)=MATMUL(R_axis(1:deg+1,1:deg+1,tBCaxis), r)`.
Edge: OPEN nothing; DIRICHLET `RHS(nB)=0`; default `r=RHS(nB-deg:nB); RHS(nB-deg:nB)=MATMUL(R_edge(nB-deg:nB,nB-deg:nB,tBCedge), r)`.
`MATMUL(M,r)`: `y(i)=sum_k M(i,k)*r(k)`, expected in ascending `k` (see section 5).

### 4.10 Evaluation routines

`sBase_eval(sf, x, deriv, iElem, base_x)` (l.1018-1066), "not efficient", point evaluation of all `deg+1` nonzero basis functions (or their `deriv`-th derivative) at `x`:
- disc (l.1037-1051): `iElem=sgrid%find_elem(x)`; `xiloc=(x-sp(iElem-1))*2.0_wp/ds(iElem)-1.0_wp` (evaluated `(((x-sp)*2)/ds)-1`);
  `deriv==0`: `LagrangeInterpolationPolys(xiloc,deg,xiIP,wBaryIP,base_x)`; `deriv>deg`: `base_x=0`; else `baseloc(:,0)=Lagrange`; `for i=1..deriv: baseloc(:,i)=MATMUL(TRANSPOSE(DmatIP),baseloc(:,i-1))*(2.0_wp/ds(iElem))`; `base_x=baseloc(:,deriv)`.
- spline (l.1052-1062): `deriv==0`: `bspl%eval_basis(x,base_x,iElem)`; `deriv>deg`: `iElem=find_elem(x)`, `base_x=0`; else `eval_basis_and_n_derivs(x,deriv,baseloc(0:deriv,:),iElem)`, `base_x=baseloc(deriv,:)`. Here `iElem` is the B-spline `jmin`, which equals the cell index.
- Elsewhere: abort `iElem==-1` (cannot occur).
Results: `iElem` = element, `base_x(0:deg)`. Global DOF index is `base_offset(iElem)+k`.

`sBase_evalDOF_base(iElem, base_x, DOFs)` (l.1106-1127): `j=base_offset(iElem); y = SUM(DOFs(j:j+deg)*base_x)`, ascending `k`, starting from 0.
`sBase_evalDOF_s(x, deriv, DOFs)` (l.1076): `eval` then `evalDOF_base`; aborts if `SIZE(DOFs) != nBase`.

`sBase_evalDOF2D_s(x, nd, deriv, DOFs(1:nBase,1:nd))` (l.1133-1158): `eval(x,deriv,iElem,base_x)`, `j=base_offset(iElem)`, then the macro `__MATVEC_T(y, DOFs(j:j+deg,:), base_x(0:deg))`, which is **active BLAS**:
`CALL DGEMV('T', deg+1, nd, 1.0, DOFs(j:j+deg,:), deg+1, base_x, 1, 0.0, y, 1)` (`defines.FPP:145-157`; the MATMUL variants are commented out).
So `y(c) = sum_k DOFs(j+k,c)*base_x(k)` through whatever DGEMV the Fortran build links. The array section is passed as a contiguous temporary with leading dimension `deg+1`.

`sBase_evalDOF_GP(deriv, DOFs)` (l.1164-1215): `deriv` 0 or `DERIV_S` (=1), else abort. For iElem=1..nElems (OpenMP, 4.6 / section 6): `j=base_offset(iElem); k=(iElem-1)*(degGP+1)+1; y_GP(k:k+degGP) = MATMUL(base_GP(:,:,iElem), DOFs(j:j+deg))` (or `base_ds_GP`). Output `y_GP(1:nGP)`.
(The same operation with a second index over modes is in `base_evalDOF` (base.F90:~232-248): `y_tmp(i:i+degGP,iMode)=MATMUL(base_GP(0:degGP,0:deg,iElem),DOFs(j:j+deg,iMode))`, `i=(iElem-1)*(degGP+1)+1`, loops `iElem=nElems_str..nElems_end`.)

`sBase_initDOF(g_IP(1:nBase))` (l.1221-1245): disc: `DOFs=g_IP` (nodal values are the DOF). Spline: `Interpol%compute_interpolant(DOFs, g_IP)` (4.11). Aborts if `SIZE(g_IP) != nBase`.

`sBase_change_base(old_sBase, iterDim, old_data, sf_data)` (l.932-1010): `iterDim` in {1,2}; `iterSize=SIZE(old_data,iterDim)`, shape checks. If `sf%compare(old_sBase)` is true: `sf_data=old_data`. Otherwise:
```
for iIP=1..sf%nBase: old_sbase%eval(sf%S_IP(iIP), 0, Elem_old(iIP), eval_old(:,iIP))
iterDim=1: for iIP, for iter: gIP(iIP,iter) = old_sbase%evalDOF_base(Elem_old(iIP), eval_old(:,iIP), old_data(iter,:))   ; sf_data(iter,:) = sf%initDOF(gIP(:,iter))
iterDim=2: same with old_data(:,iter) and sf_data(:,iter)
```
`base_change_base` (base.F90:~140) calls the Fourier part first (`f%change_base(old%f,1,old_data,tmp)`) then `s%change_base(old%s, 2, tmp, sf_data)`.
`sBase_compare` (l.872-925) returns `cond(1:5)`: grids equal (`nElems` and `grid_type` equal, **not** the values of `sp`), `nbase`, `deg`, `continuity`, same dynamic type. `degGP` is not compared. Two custom grids with equal `nElems` and `grid_type=-1` therefore compare equal even if their `sp` differ.

### 4.11 Interpolation (spline type)

`Interpol%init(bspl, greville, greville)` (sll_m_spline_interpolator_1d.F90:138-195). Non-periodic, both ends Greville, so `nbc_xmin=nbc_xmax=0`, `ntau=nbasis`.

1. `odd=modulo(deg,2)`. `dx=(xmax-xmin)/ncells` (unused further).
2. Interpolation points (non-uniform branch because `bspl%uniform=.false.`), `s_compute_interpolation_points_non_uniform` (l.~560-620):
   ```
   temp_knots(2-deg : ntau)            ! ntau = nbasis = ncells+deg
   temp_knots(2-deg:0)         = breaks(1)                       ! deg-1 copies
   temp_knots(1:ncells+1)      = breaks(1:ncells+1)
   temp_knots(ncells+2:ntau)   = breaks(ncells+1)                ! deg-1 copies
   tau(i) = SUM(temp_knots(i+1-deg:i)) * inv_deg ,  inv_deg = 1.0_wp/REAL(deg,wp)   ! i = 1..ntau ; sum of deg terms, ascending, then ONE multiplication by the reciprocal
   if odd==1: tau(1)=xmin ; tau(ntau)=xmax        ! overwritten exactly (non-periodic)
   ```
   (`breaks` here is `knots(1:ncells+1)`.) These are the Greville abscissae (averages of `deg` consecutive interior knots of the clamped knot vector). For even `deg` the first and last values are also exactly `xmin`/`xmax` by construction (all-equal sums, though `deg*x*inv_deg` is not guaranteed to round back to `x`; see section 10).
3. `s_compute_num_diags_non_uniform` (l.~630-680): `ku=kl=0`; for `i=nbc_xmin+1..nbasis-nbc_xmax`: `x=tau(i-nbc_xmin)`; `icell=find_cell(x)`; for `s=1..deg+1`: `j=icell-1+s`, `d=j-i`, `ku=max(ku,d)`, `kl=max(kl,-d)`. Finally `ku+=nbc_xmin`, `kl+=nbc_xmax` (zero here). The result is `kl=ku=deg` for these grids in practice (first row gives `ku=deg`, last row `kl=deg`); to be safe compute it the same way, because it decides the band storage and `ldab`.
4. If `deg==1`: return (no matrix, `compute_interpolant` copies `bcoef(1:nbasis)=gtau(1:nbasis)`).
5. Matrix: `matrix_type="banded"` (non-periodic), `sll_s_spline_matrix_new(matrix,"banded",nbasis,kl,ku)`. `s_build_system` (l.331-418): for `i=1..nbasis`: `x=tau(i)`; `eval_basis(x, values(1:deg+1), jmin)`; for `s=1..deg+1`: `j=modulo(jmin+s-2, nbasis)+1` (= `jmin+s-1`, no wrap since non-periodic) and `set_element(i,j,values(s))`. No Hermite rows.
6. `matrix%factorize()` -> `DGBTRF`.

`compute_interpolant(bcoef(1:nbasis), gtau(1:nbasis))` (l.240-310): `bcoef(1:nbasis)=gtau` (the Hermite rows do not exist), then `matrix%solve_inplace(1, bcoef(1:nbasis))` = `DGBTRS('N', nbasis, kl, ku, 1, q, 2*kl+ku+1, ipiv, bcoef, nbasis, info)`.
There is no periodic wrap in this configuration. `sbase%s_IP` therefore equals `tau`, and `initDOF(g)` returns the B-spline coefficients that interpolate `g` at `tau`.

### 4.12 Banded matrix layout and factorisation

`sll_t_spline_matrix_banded` (sll_m_spline_matrix_banded.F90):
- `init(n,kl,ku)`: `q(1:2*kl+ku+1, 1:n)=0`, `ipiv(1:n)=0`, `factorized=.false.` (l.88-91).
- Element `A(i,j)` is stored at `q(kl+ku+1+i-j, j)` (1-based, l.161/175/189). This is exactly the `DGBTRF` band layout with `ldab=2*kl+ku+1`: rows 1..kl are fill-in space, row `kl+ku+1` is the diagonal, rows below hold sub-diagonals. Valid when `max(1,j-ku) <= i <= min(n,j+kl)`; the code does not check bounds outside DEBUG builds.
- In 0-based column-major C with `ldab=2*kl+ku+1`: `ab[(kl+ku+i-j) + j*ldab]` for 0-based `i,j`.
- `factorize`: `DGBTRF(n,n,kl,ku,q,2*kl+ku+1,ipiv,info)`; any nonzero `info` is an error (abort).
- `solve_inplace(nrhs,bx)`: `DGBTRS('N',n,kl,ku,nrhs,q,2*kl+ku+1,ipiv,bx,n,info)`.
- `reset` (l.~97-103) zeroes `q` and `ipiv`, used by the preconditioners in mhd3d (not by sbase).
- `matvec_prod` exists but is not used by sbase/sgrid.

Dense matrix (`sll_m_spline_matrix_dense.F90`): `a(n,n)`, `DGETRF(n,n,a,n,ipiv,info)` / `DGETRS('N',n,nrhs,a,n,ipiv,bx,n,info)`. **Not used by sbase**: it is selected only in the interpolator when `bc_xmin==periodic` and the band covers the whole matrix (l.173-176). sbase always passes Greville, so the dense fallback is unreachable from this module.

---------------------------------------------------------------------------------------------------------------------------------

## 5. External calls and intrinsics with non-obvious semantics

LAPACK/BLAS (all double precision, column-major, Fortran calling convention, all arguments by reference):

| Where | Call | Arguments |
|---|---|---|
| matrix_banded.F90:223 | `DGBTRF` | `(n, n, kl, ku, q, 2*kl+ku+1, ipiv, info)`. For `kl=ku=deg<=64`, reference LAPACK uses the unblocked `DGBTF2` |
| matrix_banded.F90:255 | `DGBTRS` | `('N', n, kl, ku, nrhs, q, 2*kl+ku+1, ipiv, bx, n, info)` |
| matrix_dense.F90:174, 208 | `DGETRF`, `DGETRS` | not used here |
| linalg.F90:53,62 | `DGETRF`, `DGETRI` | `INV`: `(n,n,Ainv,n,ipiv,info)`, `(n,Ainv,n,ipiv,work(n),n,info)` |
| linalg.F90:100,107 | `DGETRF`, `DGETRS` | `SOLVE`: `(n,n,Atmp,n,ipiv,info)`, `('N',n,nRHS,Atmp,n,ipiv,X,n,info)`, `nRHS=SIZE(RHS)/SIZE(A,1)=1` |
| linalg.F90:143,150 | same | `SOLVEMAT`, `nRHS=SIZE(RHS,2)` |
| linalg.F90:184 | `DGETRF` | `getLU`: `(dimA,dimA,Atmp,dimA,ipiv,info)` |
| sbase.F90:1155 via `defines.FPP:157` | `DGEMV` | `('T', deg+1, nd, 1.0, DOFs(j:j+deg,:), deg+1, base_x, 1, 0.0, y, 1)` |

- `DGETRF` in LAPACK >= 3.6 uses the recursive `DGETRF2` for small matrices, which sums in a different order than the classic `DGETF2`. The small 1x1..6x6 matrices here are therefore sensitive to the LAPACK version and vendor (OpenBLAS ships its own `dgetrf`). To reproduce the Fortran results to rounding, link the C code against the same LAPACK/BLAS as the Fortran reference build, and call `dgetrf_`, `dgetrs_`, `dgetri_`, `dgbtrf_`, `dgbtrs_`, `dgemv_` through the Fortran interface rather than re-implementing them.
- `MATMUL(A,B)`: result element `c(i,j)=sum_k a(i,k)*b(k,j)`. gfortran's library and inline versions accumulate in ascending `k` starting from 0 (no pairwise/tree sum). With `-ffp-contract=off` in the C build (CMakeLists.txt:7) and no FMA in the Fortran build the results should be bitwise equal; check the Fortran compile flags (`-march=native` would introduce FMA).
- `SUM(x)`: sequential ascending accumulation from 0 (no vectorised reassociation without `-ffast-math`/`-fassociative-math`). `SUM(a*b*c)` computes the product `(a*b)*c` elementwise first.
- `DOT_PRODUCT` is not used by the radial module (only by `matvec_prod`, unused).
- `CEILING(x)` returns the smallest integer >= x (C `ceil` then cast). `x**2` -> `x*x`, `x**3` -> `(x*x)*x` for real `x` and constant integer exponent.
- `MOD`/`MODULO`: `modulo(deg,2)` with `deg>=1` is non-negative, no issue. `modulo(jmin+s-2,nbasis)+1` inside `s_build_system` has a non-negative argument (`jmin>=1`, `s>=1` gives `>=0`), so it equals `jmin+s-1` when `<nbasis`.
- `NINT` is not used. Integer division `(low+high)/2` and `(nElems*(r+1))/nRanks` operate on non-negative integers, same as C.
- `REAL(i,wp)` is `(double)i`. `SQRT`, `COS`, `SIN`, `ACOS`, `ATAN` call the libm of the Fortran build (glibc); results can differ in the last ulp between libm versions.
- `EPSILON(1.0_wp)` = 2.220446049250313e-16.

---------------------------------------------------------------------------------------------------------------------------------

## 6. OpenMP regions

In the radial modules there is exactly one directive set: `sBase_evalDOF_GP` (sbase.F90:1176-1182 for `deriv=0`, 1198-1204 for `DERIV_S`):
`!$OMP PARALLEL DO SCHEDULE(STATIC) DEFAULT(NONE) PRIVATE(iElem,j,k) SHARED(sf,y_GP,DOFs,deg,degGP,nElems)` over `iElem=1..nElems`.
Each iteration writes a disjoint slice `y_GP(k:k+degGP)`. There is no reduction, so the result does not depend on the thread count.

All other radial routines are serial. They are called from OpenMP regions in the callers, and they only read `sf`:
- `applyBCtoDOF`, `applyBCtoRHS` inside `!$OMP PARALLEL DO` over `iMode` (mhd3d_evalfunc.F90:877-883, 927-934, 979-986, 1076-1097, mhd3d.F90 init loops).
  They allocate temporaries (`SOLVE` copies `AR`), so they are thread safe, and they write only the DOF vector of mode `iMode`.
- `base_evalDOF`/`base_evalDOF_all` (base.F90): `!$OMP PARALLEL DO` over `iMode` for the radial part, `iGP` for the Fourier part. Disjoint writes, no reduction.
- Force assembly (mhd3d_evalfunc.F90:685-697 etc.): parallel over `iMode`, serial over `iElem` inside, accumulating `F(iBase:iBase+deg) += MATMUL(F_GP(iGP:iGP+degGP,iMode),base_GP(0:degGP,0:deg,iElem)) + MATMUL(Fds_GP(...),base_ds_GP(...))`. Order: `(F + M1) + M2` per element, elements in ascending order. Independent of thread count.
- `mass%solve_inplace`, `precond%solve_inplace` (DGBTRS) are called per mode from a parallel loop. DGBTRS itself is serial reference code (unless a threaded BLAS is linked).
No thread-count dependence arises inside the radial module.

---------------------------------------------------------------------------------------------------------------------------------

## 7. Global / module state, SAVE variables, initialisation order

- Module variables: `test_called` in `MODgvec_sGrid` (sgrid.F90:46) and in `MODgvec_sBase` (sbase.F90:245, `PRIVATE`). It is `.FALSE.` initially, set `.TRUE.` at the start of `sGrid_test`/`sBase_test`, and reset to `.FALSE.` at the end (when `testlevel>0`; when `testlevel<=0` the routine returns immediately after setting it to `.TRUE.`, so later inits skip the printing and tests). It only controls output and the self-tests, not numerical results.
- From `MODgvec_Globals` (read, not owned): `PI`, `testlevel`, `testdbg`, `nfailedMsg`, `nTestCalled`, `testUnit`, `myRank`, `nRanks`, `MPIRoot`, `Unit_stdOut`. The port can fix `myRank=0`, `nRanks=1`.
- Implicit SAVE: initialised locals `nIter=10`, `Tol=1.E-15_wp` in `LegendreGaussNodesAndWeights` and `LegGaussLobNodesAndWeights` (constants in practice).
- `PP_RealTolerance=EPSILON(1.0_wp)` and `PP_Pi=ACOS(-1.0_wp)` module parameters in `basis1d.F90:88-89`.
- Initialisation order in `InitMHD3D` (mhd3d.F90): `sgrid%init(nElems,grid_type[,sp])` (l.262/266) -> `base_new(X1_base,...)`, `base_new(X2_base,...)`, `base_new(LA_base,...)` (l.271-273), each calling `sbase_new` -> `sbase_init`. Each of these three radial bases builds its own Gauss rule, basis tables, interpolator, mass matrix and BC matrices; X1 and X2 are identical copies numerically. Later: the BC type tables (l.306-365), `InitializeMHD3D_EvalFunc` (preconditioner matrices, `mass` is not used there).
- `sf%grid` is a `POINTER` to the caller's `sgrid`. The grid must stay alive and unchanged while any `sbase` exists. `sbase_copy` re-inits with `tocopy%grid`, so the copy shares the same grid.
- Free order: `sbase_free` nullifies the grid pointer, deallocates arrays, frees the interpolator and the B-spline object (`mass` is not freed there, it is an allocatable component and is deallocated automatically).

---------------------------------------------------------------------------------------------------------------------------------

## 8. Porting notes for C

### 8.1 Pitfalls

- **Indexing/bounds.** Fortran arrays use custom bounds: `sp(0:nElems)`, `ds(1:nElems)`, `base_GP(0:degGP,0:deg,1:nElems)`, `base_dsAxis(0:deg,1:deg+1)`, `base_dsEdge(0:deg,nBase-deg:nBase)`,
  `nDOF_BC(-(deg+1):6)`, `A_Axis(1:deg+1,1:deg+1,-(deg+1):6)`, `A_Edge(nBase-deg:nBase,nBase-deg:nBase,1:6)`, `knots(1-deg:nElems+1+deg)`, `DOFs(1:nBase)`.
  Suggested convention: keep 1-based DOF numbering in the API documentation but 0-based storage in C. Use small index macros with the Fortran lower bounds baked in (e.g. `IDX_A_AXIS(i,j,ibc)`) rather than manual offsets, to keep the code diffable against the Fortran. Edge matrices: store with local indices `0..deg` (row `nBase-deg+r`).
  The BC index runs from `-(deg+1)` to 6; offset it by `deg+1` for storage. Index 0 is m=0.
- **Column-major.** `A_Axis(i,j,k)`, `base_GP(k,j,e)`, `q(r,c)` are column-major; keep that layout for anything passed to LAPACK/BLAS (`q`, `AR`, `A_s`). For `base_GP(0:degGP,0:deg,1:nElems)` store as `base_GP[e][j][k]` with `k` fastest, so that `base_GP(:,:,e)` is a contiguous column-major block.
- **Array-expression semantics.** `A(i,:)=B(drv,:)/B(drv,i)` evaluates the RHS fully before assigning. `sf%A_Edge(nBase+1-i,:,iBC) = ... - row_j*(scalar)` uses a scalar factor computed before the assignment; replicate by computing the factor first.
  `x = MATMUL(R, x)` in `applyBC`: Fortran evaluates into a temporary. The C version needs a temporary.
- **Scalar factors.** `(2.0_wp/ds)` is computed first and then multiplies; `0.5*w*ds` evaluates left to right; `Greville` uses `sum*inv_deg`, not `sum/deg`.
- **`REAL(i,wp)/REAL(n,wp)`** for `sp`: `(double)i/(double)n`.
- **Single-precision literal** `0.4**3` in `GRID_TYPE_BUMP_EDGE` (see 4.1).
- **`getLU` pivot undoing** loop runs `i` descending; do not reorder.
- **Two preconditioning passes for m=0** (see 4.8).
- **Optional arguments**: only `sp_in` in `sGrid_init` (maps to a nullable `const double *sp_in`), and `is_same`/`cond_out` in `sBase_compare` (use two output pointers that may be NULL).
- **Polymorphism** (`CLASS(c_sbase)`, `CLASS(t_sbase)`, `SELECT TYPE`, deferred procedures): only two leaf types exist, `disc` and `spl`. Suggested C equivalent: one struct `sbase_t` with a `kind` enum (`SBASE_DISC`, `SBASE_SPL`) and a union or optional sub-struct for the type-specific data (`xiIP, wbaryIP, DmatIP` for disc; `bspl, interp` for spline). Dispatch by `switch(kind)` in `sbase_eval`, `sbase_initDOF`, `sbase_init`, `sbase_free`, `sbase_compare`. Function pointers are not needed. The B-spline library only needs the non-uniform, non-periodic class, so implement it as plain functions on a `bspl_t` struct with `knots` stored with offset `deg` (`knots[i-1+deg]` is `knots(i)`).
- **Assumed-shape arrays and sections.** `old_data(iter,:)` (strided row) and `DOFs(j:j+deg,iMode)` map to `data[iter + ld*k]` / pointer + offset. Be careful with `evalDOF2D_s`, where `DOFs(j:j+deg,:)` with leading dimension `deg+1` is passed to DGEMV as a packed temporary. Pass `lda=nBase` with a pointer to `DOFs(j,1)` instead (equivalent for `dgemv`, same arithmetic).
- **MPI** (`nElems_str/end`, `nGP_str/end`, `offset_elem`): the C build has no MPI. Serial values: `nElems_str=1`, `nElems_end=nElems`, `nGP_str=1`, `nGP_end=nGP`. Keep the fields so that downstream code written with these bounds works unchanged.
- **Aborts**: the Fortran code calls `abort(...)` for invalid input; use a single `gvec_abort(file,line,msg)`.
- **Libm**: results of `cos`, `sin`, `sqrt`, `acos`, `atan` must be the same function as in the Fortran build (same glibc) to avoid 1-ulp differences in `xiIP`, `sp`, Gauss points.
- **Integer types**: `ipiv` and LAPACK integers are 32-bit (`int`), unless the BLAS is ILP64.

### 8.2 Suggested C API

```c
/* ---- sgrid ---- */
enum { GRID_CUSTOM=-1, GRID_UNIFORM=0, GRID_SQRT_S=1, GRID_S2=2, GRID_BUMP=3, GRID_BUMP_EDGE=4 };
typedef struct {
  int nElems, grid_type;
  int nElems_str, nElems_end;        /* 1-based, serial: 1, nElems */
  double *sp;                        /* [nElems+1],  sp[i] = Fortran sp(i)     */
  double *ds;                        /* [nElems+1],  ds[i] = Fortran ds(i), ds[0] unused */
} sgrid_t;
int  sgrid_init(sgrid_t *g, int nElems, int grid_type, const double *sp_in /* NULL if absent */);
int  sgrid_find_elem(const sgrid_t *g, double x);                  /* 1-based element */
int  sgrid_compare(const sgrid_t *a, const sgrid_t *b);            /* nElems and grid_type only */
int  sgrid_copy(sgrid_t *dst, const sgrid_t *src);
void sgrid_free(sgrid_t *g);

/* ---- basis1d ---- */
void legendre_gauss_nodes_weights(int N, double *xGP /*[N+1]*/, double *wGP /*[N+1], may be NULL*/);
void legendre_poly_and_deriv(int N, double x, double *L, double *Lder);
void barycentric_weights(int N, const double *x, double *w);
void polynomial_derivative_matrix(int N, const double *x, double *D /* (N+1)x(N+1) column-major, D(i,j)=D[i+j*(N+1)] */);
void lagrange_interpolation_polys(double x, int N, const double *xGP, const double *wBary, double *L);
void initialize_vandermonde(int N_in, int N_out, const double *wBary, const double *xi_in, const double *xi_out, double *Vdm /*(N_out+1)x(N_in+1) colmajor*/);

/* ---- bsplines (non-uniform, open, non-periodic) ---- */
typedef struct { int degree, ncells, nbasis; double xmin, xmax; double *knots_mem; /* knots(i)=knots_mem[i-1+degree], i=1-degree..ncells+1+degree */ } bspl_t;
int  bspl_init(bspl_t *b, int degree, int ncells, const double *breaks /*[ncells+1]*/);
int  bspl_find_cell(const bspl_t *b, double x);                                  /* 1-based */
void bspl_eval_basis(const bspl_t *b, double x, double *values /*[deg+1]*/, int *jmin);
void bspl_eval_deriv(const bspl_t *b, double x, double *derivs /*[deg+1]*/, int *jmin);
void bspl_eval_basis_and_n_derivs(const bspl_t *b, double x, int n, double *derivs /*(n+1)x(deg+1) colmajor: derivs(k,j)=derivs[k+j*(n+1)]*/, int *jmin);
void bspl_free(bspl_t *b);

/* ---- banded matrix ---- */
typedef struct { int n, kl, ku, factorized; int *ipiv; double *q; /* ldab=2*kl+ku+1 */ } bandmat_t;
void bandmat_init(bandmat_t *m, int n, int kl, int ku);
void bandmat_set (bandmat_t *m, int i, int j, double a);          /* 1-based i,j */
void bandmat_add (bandmat_t *m, int i, int j, double a);
void bandmat_reset(bandmat_t *m);
int  bandmat_factorize(bandmat_t *m);                              /* dgbtrf_ */
int  bandmat_solve_inplace(const bandmat_t *m, int nrhs, double *bx); /* dgbtrs_('N') */
void bandmat_free(bandmat_t *m);

/* ---- interpolator ---- */
typedef struct { const bspl_t *bspl; int degree, nbasis; double *tau; bandmat_t mat; int has_mat; } spl_interp_t;
int  spl_interp_init(spl_interp_t *s, const bspl_t *b);           /* Greville both ends */
void spl_interp_compute(const spl_interp_t *s, const double *gtau /*[nbasis]*/, double *bcoef /*[nbasis]*/);
void spl_interp_free(spl_interp_t *s);

/* ---- sbase ---- */
enum { SBASE_DISC, SBASE_SPL };
typedef struct {
  int kind;                                  /* SBASE_DISC if continuity==-1, SBASE_SPL if continuity==deg-1 */
  const sgrid_t *grid;                       /* not owned */
  int deg, degGP, continuity, nGP, nGP_str, nGP_end, nBase;
  double *xi_GP, *w_GPloc;                   /* [degGP+1] */
  double *w_GP, *s_GP;                       /* [nGP]      index iGP-1 for Fortran iGP */
  double *s_IP;                              /* [nBase] */
  int    *base_offset;                       /* [nElems]   Fortran values (1-based) of base_offset(iElem), stored at [iElem-1] */
  double *base_GP, *base_ds_GP;              /* (degGP+1)x(deg+1)xnElems, k fastest, then j, then elem */
  double *base_dsAxis;                       /* (deg+1)x(deg+1): [drv + (col-1)*(deg+1)] */
  double *base_dsEdge;                       /* (deg+1)x(deg+1): [drv + (col-(nBase-deg))*(deg+1)] */
  int    *nDOF_BC;                           /* [deg+8], index iBC+(deg+1) for iBC=-(deg+1)..6 */
  double *A_Axis,*invA_Axis,*R_Axis,*AR_Axis;/* (deg+1)^2 x (deg+8), column-major per slice */
  double *A_Edge,*invA_Edge,*R_Edge,*AR_Edge;/* (deg+1)^2 x 6, slice index iBC-1, local rows/cols r=index-(nBase-deg) */
  bandmat_t mass;
  /* disc only */ double *xiIP,*wbaryIP,*DmatIP;
  /* spl only  */ bspl_t bspl; spl_interp_t interp;
} sbase_t;

int  sbase_init(sbase_t *s, int deg, int continuity, const sgrid_t *grid, int degGP);   /* sbase_new + init */
void sbase_free(sbase_t *s);
int  sbase_compare(const sbase_t *a, const sbase_t *b, int cond_out[5] /*may be NULL*/);
void sbase_eval(const sbase_t *s, double x, int deriv, int *iElem, double *base_x /*[deg+1]*/);
double sbase_evalDOF_base(const sbase_t *s, int iElem, const double *base_x, const double *DOFs);
double sbase_evalDOF_s(const sbase_t *s, double x, int deriv, const double *DOFs);
void   sbase_evalDOF2D_s(const sbase_t *s, double x, int nd, int deriv, const double *DOFs /*nBase x nd colmajor*/, double *y /*[nd]*/);
void   sbase_evalDOF_GP(const sbase_t *s, int deriv /*0 or 1*/, const double *DOFs, double *y_GP /*[nGP]*/);
void   sbase_initDOF(const sbase_t *s, const double *g_IP /*[nBase]*/, double *DOFs /*[nBase]*/);
void   sbase_applyBCtoDOF(const sbase_t *s, double *DOFs, const int BC_type[2], const double BC_val[2]);
void   sbase_applyBCtoRHS(const sbase_t *s, double *RHS, const int BC_type[2]);
void   sbase_change_base(const sbase_t *s, const sbase_t *old, int iterDim, int n0, int n1, const double *old_data, double *sf_data);
```
`BC_type` values are the Fortran integers (`BC_TYPE_*` and `-m`). All "1-based" arguments (`iElem`, `i`, `j`) keep Fortran numbering at the API boundary.

---------------------------------------------------------------------------------------------------------------------------------

## 9. Dump points for verification

The Fortran has no dump facility; the plan is to add `dump('name', array)` calls at these points in a copy of the source.
Line numbers refer to the pinned commit. Shapes are Fortran shapes. Items are ordered so that each stage can be tested on its own.

| # | file:line | routine | variable | shape | tests |
|---|---|---|---|---|---|
| 1 | `grid/sgrid.F90:~141` (after the `ds` loop, before `END ASSOCIATE`) | `sGrid_init` | `sp`, `ds` | `(0:nElems)`, `(1:nElems)` | all grid types incl. bump_edge (single-precision literal) and custom |
| 2 | `grid/sgrid.F90:309` (before `END FUNCTION`) | `sGrid_find_elem` | `iElem` for a list of `x` incl. points on `sp(i)`, 0, 1, within 1 ulp of `sp(i)` | scalar | tie rules, CEILING branches vs bisection |
| 3 | `base/basis1d.F90:389` | `LegendreGaussNodesAndWeights` | `xGP`, `wGP` for N=0,1,2,3,6,7,8 | `(0:N)` | Gauss rule bitwise |
| 4 | `base/basis1d.F90:216` | `LegendrePolynomialAndDerivative` | `L`, `Lder` for chosen (N,x) | scalar | normalisation and recursion |
| 5 | `sbase.F90:377` (after the `iElem` loop, l.379) | `sBase_init` | `w_GPloc`, `xi_GP`, `w_GP`, `s_GP` | `(0:degGP)`, `(0:degGP)`, `(nGP)`, `(nGP)` | global GP arrays |
| 6 | `sbase.F90:401` (after `BarycentricWeights`, disc) | `sBase_init` | `xiIP`, `wBaryIP` | `(0:deg)` | disc nodes |
| 7 | `sbase.F90:404` (after `InitializeVandermonde`) | `sBase_init` | `VdmGP` | `(0:degGP,0:deg)` | Lagrange evaluation |
| 8 | `sbase.F90:405` (after `MthPolynomialDerivativeMatrix`) | `sBase_init` | `DmatIP` | `(0:deg,0:deg)` | nodal derivative matrix |
| 9 | `sbase.F90:424` (end of disc branch) | `sBase_init` | `base_GP`, `base_ds_GP`, `base_offset`, `base_dsAxis`, `base_dsEdge`, `s_IP` | per section 2.2 | disc tables |
| 10 | `sll_m_bsplines_non_uniform.F90:~98` (end of `init`) | `bsplines_non_uniform%init` | `knots` | `(1-deg:ncells+1+deg)` | knot vector |
| 11 | `sbase.F90:~465` (after the Gauss point loop, spline) | `sBase_init` | `base_GP`, `base_ds_GP`, `base_offset` | per 2.2 | `eval_basis`, `eval_deriv` |
| 12 | `sbase.F90:~476` (after `base_dsEdge` assignment) | `sBase_init` | `base_dsAxis`, `base_dsEdge` | `(0:deg,1:deg+1)`, `(0:deg,nBase-deg:nBase)` | `eval_basis_and_n_derivs` |
| 13 | `sll_m_bsplines_non_uniform.F90:~403` (end of `eval_basis_and_n_derivs`) | same | `ndu`, `derivs` for chosen `x`, `n` | `(0:deg,0:deg)`, `(0:n,0:deg)` | intermediate triangular array |
| 14 | `sll_m_spline_interpolator_1d.F90:~188` (before `s_build_system`) | `interpolator%init` | `tau`, `kl`, `ku` | `(nbasis)`, scalars | Greville points, band widths |
| 15 | `sll_m_spline_interpolator_1d.F90:191` (before / after `factorize`) | same | `matrix%q` before, `matrix%q` and `matrix%ipiv` after | `(2*kl+ku+1,nbasis)`, `(nbasis)` | interpolation matrix and LU |
| 16 | `sll_m_spline_interpolator_1d.F90:304` (after `solve_inplace`) | `compute_interpolant` | `gtau`, `bcoef` for a test function | `(nbasis)` | interpolation solve |
| 17 | `sbase.F90:494` (before `factorize`) and `:495` (after) | `sBase_init` | `mass%q`, then `mass%q` + `mass%ipiv` | `(3*deg+1,nBase)`, `(nBase)` | mass matrix assembly order and LU |
| 18 | `sbase.F90:~517-522` (inside the `iBC` loop after the `A_Axis`/`A_Edge` row assignments) | `sBase_init` | `A_Axis(:,:,iBC)`, `A_Edge(:,:,iBC)` (raw rows), `BC_derivs(1:nD)`, `nD` | `(deg+1,deg+1)` | derivative selection and normalisation |
| 19 | `sbase.F90:538` (after axis preconditioning) | `sBase_init` | `PLmat(1:nD,1:nD)`, `Umat(1:nD,1:nD)`, `A_axis(:,:,iBC)` | `(nD,nD)`, `(deg+1,deg+1)` | `getLU`, `SOLVEMAT` |
| 20 | `sbase.F90:548` (after edge elimination) | `sBase_init` | `A_Edge(:,:,iBC)` | `(nBase-deg:nBase)^2` | edge elimination |
| 21 | `sbase.F90:589` (end of `iBC` body) | `sBase_init` | for each `iBC=1..6`: `nDOF_BC`, `A_Axis`, `R_Axis`, `AR_Axis`, `invA_Axis`, `A_Edge`, `R_Edge`, `AR_Edge`, `invA_Edge` | `(deg+1,deg+1)` each | fixed BC types |
| 22 | `sbase.F90:604` (after the m=0 copy) | `sBase_init` | `A_Axis(:,:,0)`, `nDOF_BC(0)` | `(deg+1,deg+1)` | check of the double-preconditioning of m=0 |
| 23 | `sbase.F90:656` (before the `m` precondition loop) | `sBase_init` | `A_Axis(:,:,-m)`, `nDOF_BC(-m)`, `BC_derivs`, m=0..deg+1 | `(deg+1,deg+1)` | raw m-dependent rows |
| 24 | `sbase.F90:700` (end of the `m` loop) | `sBase_init` | `A_Axis`, `R_Axis`, `AR_Axis`, `invA_Axis` for `-m`, m=0..deg+1 | `(deg+1,deg+1)` | final m-dependent matrices |
| 25 | `sbase.F90:702` (end of init) | `sBase_init` | `nDOF_BC(-(deg+1):6)` | `(deg+8)` | all BC counts |
| 26 | `sbase.F90:1065` (end of `sBase_eval`) | `sBase_eval` | `iElem`, `base_x` for several `x` and `deriv=0..deg` | scalar, `(0:deg)` | pointwise evaluation, both types |
| 27 | `sbase.F90:1215` (end of `evalDOF_GP`) | `sBase_evalDOF_GP` | `y_GP` for `deriv=0,1` and random `DOFs` | `(nGP)` | table evaluation |
| 28 | `sbase.F90:1245` (end of `initDOF`) | `sBase_initDOF` | `g_IP`, `DOFs` | `(nBase)` | interpolation |
| 29 | `sbase.F90:1355` (end of `applyBCtoDOF_LGM`) | `sBase_applyBCtoDOF_LGM` | input `DOFs`, `BC_Type`, `BC_val`, output `DOFs` for several types (including `-m`) | `(nBase)` | LGM solve |
| 30 | `sbase.F90:1405` (end of `applyBCtoRHS`) | `sBase_applyBCtoRHS` | input `RHS`, `BC_Type`, output `RHS` | `(nBase)` | RHS projection |
| 31 | `sbase.F90:1155` | `sBase_evalDOF2D_s` | `y(1:nd)` for given `x`, `DOFs` | `(nd)` | the DGEMV path |
| 32 | `sbase.F90:1010` (end of `change_base`) | `sBase_change_base` | `old_data`, `sf_data` for two different bases | `(nBase_old,n)`, `(nBase,n)` | base change incl. `s_IP` use |
| 33 | `functionals/mhd3d/mhd3d_evalfunc.F90:697` (after the X1 force radial assembly) | `EvalForce` | `F_MHD3D%X1(:,iMode)` | `(nBase,modes)` | radial assembly order |
| 34 | `functionals/mhd3d/mhd3d_evalfunc.F90:1002` | `EvalForce` | `LA(:,iMode)` after `mass%solve_inplace` (needs `PrecondType=0`) | `(nBase)` | DGBTRS with mass |

For items 18-24 and 29-30 test at least `deg=3,5` and both a `-m` index with `nD<deg+1` and with `nD==deg+1` (m=deg+1).
Suggested input matrix for the C tests: `deg` in {1,2,3,5}, `nElems` in {1,2,5,12}, `degGP=deg+2`, grid types 0..4 and one custom grid, both continuity values, `deg=0` disc.

---------------------------------------------------------------------------------------------------------------------------------

## 10. Open questions / things I could not determine

1. **`GRID_TYPE_BUMP_EDGE` single-precision literal** (sgrid.F90:129): confirm by a dump of `sp`. If `sp(nElems) != 1` the grid ends slightly beyond 1; this also makes `sGrid_test` test 103 (`|sp(nElems)-1|<1e-11`) fail when `testlevel>=1`. Whether gfortran folds `0.4**3` as a single-precision constant (round once) or multiplies in single, I cannot say from the source alone.
2. **`AR_Axis`, `AR_Edge` are never initialised** (`sbase_alloc` zeroes `A, invA, R` but not `AR`, l.745-762). They are set for every `iBC` with `nD>0 .AND. deg>0`, and for the m-dependent indices (`nD<deg+1` or the else-branch). Unset cases: `BC_TYPE_OPEN` (not used by `applyBC`) and every BC type when `deg==0` (disc). With `deg=0` and `BC_TYPE_SYMM/SYMMZERO/ANTISYMM/NEUMANN` the LGM routine would `SOLVE` an uninitialised matrix. `R_Edge`/`AR_Edge` are only filled for `iBC=1..6` and the edge never uses `-m`. Probably unreachable in production (deg=5). The C port should zero `AR`.
3. **BLAS/LAPACK rounding.** `DGETRF` (recursive in LAPACK >= 3.6, vendor-optimised in OpenBLAS/MKL), `DGBTRF` (reference `DGBTF2` or vendor), `DGEMV` kernel order and FMA. I do not know which library the Fortran reference build links. The note's recommendation is to call the same library. The Python package `gvec` wheel's bundled LAPACK is a place to check.
4. **FMA / compile flags of the Fortran build** (`-O?`, `-march`, `-ffp-contract`) are not in the source tree I was given (`upstream/` contains only `src` and `python`). They decide whether `MATMUL`/`SUM` expressions are fused.
5. **gfortran `MATMUL` internals.** I assumed ascending-`k` accumulation starting at zero for `MATMUL` (matrix-matrix, matrix-vector, vector-matrix) in the library and in inlined small cases. This is true of the libgfortran generic implementation I know of, but I did not check the build's `-finline-matmul-limit` or `-fexternal-blas` settings. A dump of `base_ds_GP` (item 9) tests it.
6. **Greville points for even `deg`**: `tau(1)` and `tau(ntau)` are not forced to `xmin`/`xmax` (only when `odd==1`), they equal `deg*xmin*inv_deg`, which may differ from `xmin` by one ulp for some `deg` (e.g. `deg=6`: `6*0*(1/6)=0` exactly, but the right end `6*1.0*(1.0/6)` is `1.0` only if the sum `1+1+1+1+1+1=6` times `0.16666666666666666` rounds to 1). Check with a dump of `tau` for `deg=2,4,6`.
7. **`sBase_test` / `sGrid_test`** were not read in full for side effects beyond printing; they run at init when `testlevel>0`. I assumed they have no effect on the data (they create separate `sbase`/`sgrid` objects).
8. **`sll_p_greville` periodic branches** and the uniform B-spline class are not used by sbase; `sll_m_bsplines_uniform.F90` was not read. If `breaks` were ever omitted the uniform class would be used.
9. **`mhd3d_evalfunc.F90` preconditioner assembly** (l.1245-1530) uses the same banded matrix class and `base_ds_GP`/`base_GP` tables. Its exact accumulation order belongs to the MHD3D note. Only the BC rows (`R_axis*P`, `A_axis` rows) were read here.
10. **`sBase_evalDOF2D_s`** passes `DOFs(j:j+deg,:)` to `DGEMV`. gfortran copies it into a temporary, whose order I assumed to be the same as the section (no effect on the result because DGEMV reads each column).
11. **`degGP` check message** says "must be > deg" while the code tests `degGP < deg` (l.331). The allowed case `degGP==deg` is accepted. Mass-matrix exactness requires `degGP >= deg` for the spline mass (integrand degree `2*deg`, Gauss exactness `2*degGP+1`), which is satisfied.
