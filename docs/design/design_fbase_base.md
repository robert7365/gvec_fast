# Design note: Fourier (theta, zeta) basis `fbase` and tensor-product basis `base`

Upstream source (read-only): `gvec_c/upstream/src` (commit in `upstream/COMMIT`).
Paths below are relative to `upstream/src`. Line numbers refer to those files as pinned.
`wp` = `selected_real_kind(15,307)` = IEEE double (`globals/globals.F90:30`). `TWOPI = 2*ACOS(-1.0_wp)` (`globals.F90:34-35`).

Files read in full: `base/fbase.F90` (1952 lines, of which lines 1271-1949 are the self-test `fBase_test`), `base/base.F90` (569 lines), `defines.FPP` (BLAS macros). `globals/linalg.F90` is not called by either file (checked: neither imports `MODgvec_linalg`). Helpers actually used from `globals.F90`: `wp`, `TWOPI`, `abort`, `MPIRoot`, `myRank`, `nRanks`, `Unit_stdOut`, and the test globals `testlevel/testdbg/...`.

---------------------------------------------------------------------------------------------------

## 1. Purpose and where it is used

`fbase` (`MODgvec_fBase`, type `t_fBase`, `fbase.F90:17-99`) is a real 2D Fourier basis in the two angles (theta, zeta), `sin(m*theta - n*nfp*zeta)` and/or `cos(m*theta - n*nfp*zeta)`. It also owns the (theta, zeta) integration grid (equidistant, midpoint, trapezoidal/rectangle rule, spectral accuracy) and the pre-evaluated basis functions on that grid.

`base` (`MODgvec_base`, type `t_base`, `base.F90:35-53`) pairs one radial basis `s` (`t_sbase`, B-splines, other module) with one `f` (`t_fbase`). It only adds: constructor, `change_base`, and evaluation of a (nBase x modes) DOF array at all radial Gauss points x all (theta,zeta) integration points (`evalDOF`, `evalDOF_all`) or at one point (`evalDOF_x`).

Three `t_base` objects exist in a run: `X1_base`, `X2_base`, `LA_base` (`functionals/mhd3d/mhd3d.F90:271-273`). Callers (grep of `src`):

| Caller | Lines | Used fbase/base routines |
|---|---|---|
| `functionals/mhd3d/mhd3d.F90` | 271-273 (`base_new`), 275 (`X1_base%f%zeta_IP` to hmap), 313-321 (`zero_odd_even`, `Xmn(1,:)` for BC), 392-416 (`Xmn`,`nfp` map input coefficients to modes), 887-888 (`initDOF`), 869-870 (`evalDOF_IP(0,..)`) | construction, `initDOF`, `evalDOF_IP`, `Xmn`, `zero_odd_even` |
| `functionals/mhd3d/mhd3d_evalfunc.F90` | 132 (`d_thet*d_zeta`), 279/287/390 (`evalDOF_all`), 282/290 (`evalDOF((DERIV_S,0))`), 293-296 (`f%evalDOF_IP` boundary), 676-679, 766-769, 820-821 (`f%projectIPtoDOF`, inside OMP loop over iGP), 1265/1348/1427 (`1/snorm_base`), 1628/1632 (`projectIPtoDOF` boundary force) | hot path of the minimizer |
| `functionals/mhd3d/lambda_solve.F90` | 99-107 (`evalDOF_IP` with 0, DERIV_THET, DERIV_ZETA), 221-222 (`projectIPtoDOF`), OMP loops | lambda solve |
| `functionals/mhd3d/mhd3d_visu.F90` | many (`evalDOF_x`, all derivative kinds up to `DERIV_ZETA_ZETA`) | output only |
| `pygvec/state.F90` | 447-448 (`thet_IP`,`zeta_IP`), 564-586 (`mn_nyq`,`d_thet`,`d_zeta`), 703-749 (`evalDOF_xn`), 786-795 (`evalDOF_x`), 831-877 (`evalDOF_xn_tens`) | Python state evaluation (`evaluate_base_tens`, `evaluate_base_list_tz`) |
| `hmap/hmap_axisNB.F90` | 196 (`t_fBase((/0,n_max/),(/1,nzeta/),nfp,"_sincos_",.FALSE.)`), 291 (`initDOF(..., thet_zeta_start=(/0.,zeta(1)/))`), 1280-1292 (`eval`) | axis frame Fourier series; only m=0 modes, one theta point |
| `readstate/readstate.F90` | 172, 177-181 (rebuild bases from state file; `mn_max_r = (MAXVAL(m), MAXVAL(n)/nfp)`) | restart read |
| `readstate/boundaryFromFile.F90` | 220-237 (`t_fBase` with `mn_nyq=(ntheta,nzeta)` of the boundary file) | boundary from netCDF |
| `restart/restart.F90` | 125 (writes `nfp, degGP, mn_nyq`) | state write |
| `transform_sfl/*`, `gvec_to_jorek`, `gvec_to_gene`, `gvec_to_hopr`, `gvec_to_castor3d`, `analyze`, `vmec` | various | out of scope for the first port |

`hmap_axisNB` (which hmap ids use it is a question for the hmap owner, see section 10 item 6) and `pygvec/state.F90` are the places where the *non-IP* paths (`eval`, `evalDOF_xn`, `evalDOF_xn_tens`, `projectxntoDOF`) matter. The solver proper uses only `init`, `evalDOF_IP`, `projectIPtoDOF`, `initDOF`, `change_base` (restart/stage change of resolution), plus the public arrays.

---------------------------------------------------------------------------------------------------

## 2. Data structures

Fortran arrays are column-major. "Set at init" means set once in `fBase_init`; nothing in `t_fBase` is modified after init (all evaluation routines take `sf` as `INTENT(IN)`).

### 2.1 `TYPE t_fBase` (`fbase.F90:26-68`)

| Field | Type / shape / bounds | Meaning | Set |
|---|---|---|---|
| `mn_max(2)` | `INTEGER` | `(m_max, n_max)`; n counts in units of `nfp` | init (169) |
| `mn_nyq(2)` | `INTEGER` | number of integration points `(m_nyq, n_nyq)` in theta, zeta | init (170) |
| `mn_IP` | `INTEGER` | `mn_nyq(1)*mn_nyq(2)` | init (171) |
| `nfp` | `INTEGER` | number of field periods | init (172) |
| `sin_cos` | `INTEGER` | `_SIN_=1`, `_COS_=2`, `_SINCOS_=3` (`defines.FPP:115-117`) | init (174-184) |
| `exclude_mn_zero` | `LOGICAL` | drop m=n=0 cosine mode | init (173) |
| `modes` | `INTEGER` | total number of modes | init (199-216) |
| `modes_str, modes_end` | `INTEGER` | MPI range of modes; with 1 rank `1..modes` | init (221-223) |
| `offset_modes(0:nRanks)` | `INTEGER` | `offset_modes(r+1)=(modes*(r+1))/nRanks` (integer division), `offset_modes(0)=0` | init (219-222). Not used by numerics. |
| `whichRank(:)` | declared, never allocated or used | | |
| `initialized` | `LOGICAL`, default `.FALSE.` | | init (391), free |
| `sin_range(2)` | `INTEGER` | sine modes are `sin_range(1)+1 : sin_range(2)` | init (203-214) |
| `cos_range(2)` | `INTEGER` | cosine modes are `cos_range(1)+1 : cos_range(2)` | init (203-214) |
| `mn_zero_mode` | `INTEGER` | index of the m=n=0 cosine mode, `-1` if absent | init (252, 257) |
| `d_thet` | `REAL(wp)` | theta weight `TWOPI/REAL(m_nyq)` | init (300) |
| `d_zeta` | `REAL(wp)` | zeta weight for the full 2pi range, see 4.2 | init (301, 319) |
| `Xmn(1:2,1:modes)` | `INTEGER` | `Xmn(1,i)=m`, `Xmn(2,i)=n*nfp` (nfp already multiplied in) | init (244-264) |
| `zero_odd_even(1:modes)` | `INTEGER` | parity class, 4.3 | init (271-291) |
| `x_IP(1:2,1:mn_IP)` | `REAL(wp)` | `(theta_i, zeta_i)`, theta fastest | init (311-317) |
| `thet_IP(1:m_nyq)` | `REAL(wp)` | 1D theta positions | init (304) |
| `zeta_IP(1:n_nyq)` | `REAL(wp)` | 1D zeta positions in `[0, 2pi/nfp]` | init (307) |
| `base_IP(1:mn_IP,1:modes)` | `REAL(wp)` | basis values at IP | init (330-345) |
| `base_dthet_IP(1:mn_IP,1:modes)` | `REAL(wp)` | d/dtheta of basis | init |
| `base_dzeta_IP(1:mn_IP,1:modes)` | `REAL(wp)` | d/dzeta of basis | init |
| `snorm_base(1:modes)` | `REAL(wp)` | 1/norm, `1/(4pi^2)` for m=n=0, else `2/(4pi^2)` | init (293-297) |
| `mTotal1D` | `INTEGER` | `m_max+1` (sin or cos), `2*(m_max+1)` (sincos) | init (206, 211, 216) |
| `base1D_IPthet(1:m_nyq,1:2,1:mTotal1D)` | `REAL(wp)` | 1D theta factors, see 4.7 | init (351-370) |
| `base1D_dthet_IPthet(1:m_nyq,1:2,1:mTotal1D)` | `REAL(wp)` | d/dtheta of those | init |
| `base1D_IPzeta(1:2,-n_max:n_max,1:n_nyq)` | `REAL(wp)` | 1D zeta factors `(cos(n*nfp*z), sin(n*nfp*z))` | init (374-382) |
| `base1D_dzeta_IPzeta(1:2,-n_max:n_max,1:n_nyq)` | `REAL(wp)` | d/dzeta of those | init |

Allocation is in `fBase_alloc` (`fbase.F90:401-425`); free in `fBase_free` (432-466). Note: `base_IP`, `base_dthet_IP`, `base_dzeta_IP` are `mn_IP x modes` doubles each (for M6 N16, nfp=?, mn_nyq about (25, 1+4*(16+n_max_hmap)), this is the largest memory item; they are only used in the explicit DGEMV paths, see 4.12).

### 2.2 `TYPE t_base` (`base.F90:35-53`)

| Field | Type | Meaning |
|---|---|---|
| `initialized` | `LOGICAL` | set in `base_new` (92) |
| `s` | `CLASS(t_sbase),ALLOCATABLE` | radial basis (other module). Fields used here: `nBase`, `deg`, `degGP`, `nGP_str`, `nGP_end`, `base_offset(iElem)`, `base_GP(0:degGP,0:deg,iElem)`, `base_ds_GP(0:degGP,0:deg,iElem)`, `grid%nElems_str`, `grid%nElems_end`, method `evalDOF_s`, `change_base`, `copy`, `compare`, `free` |
| `f` | `TYPE(t_fbase)` | angular basis, directly embedded |

DOF layout in the solver: `DOFs(1:nBase, 1:modes)`, radial index fastest (`base.F90:195`, `mhd3d.F90:300`: `nDOF = nBase*modes`). Evaluated output: `y_IP_GP(1:mn_IP, nGP_str:nGP_end)`, point index fastest. Both axes are plain Fortran arrays; no extra padding.

---------------------------------------------------------------------------------------------------

## 3. Parameters read from the parameter file

`fbase`/`base` read no parameters themselves. They get everything through constructor arguments. The parameters are read in `functionals/mhd3d/mhd3d.F90` (`InitMHD3D`). `GET*` functions are in `globals/readintools.F90`.

| Name | Type | Default | Where | Effect |
|---|---|---|---|---|
| `X1_mn_max` | `INTEGER(2)` | `proposal_mn_max=(/2,0/)` (line 99) | 225 | `(m_max, n_max)` for X1 |
| `X2_mn_max` | `INTEGER(2)` | same | 226 | for X2 |
| `LA_mn_max` | `INTEGER(2)` | same | 233 | for lambda |
| `X1_sin_cos` | `CHARACTER(8)` | `"_cos_"` (line 100) | 227 | `"_sin_"`, `"_cos_"`, `"_sincos_"` |
| `X2_sin_cos` | `CHARACTER(8)` | `"_sin_"` (101) | 228 | |
| `LA_sin_cos` | `CHARACTER(8)` | `"_sin_"` (102) | 234 | |
| `nfp` | `INTEGER` | none (required) | 143, read only if `hmap%nfp==-1` (141); otherwise `hmap%nfp` is used | `nfp_loc` |
| `fac_nyq` | `INTEGER` | 4 (123) | 123 | integration-point factor; `-1` switches to reading `mn_nyq` (236-246) |
| `mn_nyq` | `INTEGER(2)` | none | 240, only if `fac_nyq==-1` | direct integration points; warns if smaller than the formula (241-246) but does not abort |
| `hmap%n_max` | from hmap | | used in 239, 249 | extra zeta resolution required by the map |

Overrides of the defaults: for VMEC init (`which_init=1`, lines 160-182) `proposal_mn_max=(/mpol-1, ntor/)` and `_sincos_` for all three if `lasym`; for boundary-from-file (`getBoundaryFromFile=1`, 199-212) `nfp_loc=BFF%nfp`, `proposal_mn_max=(/BFF%m_max,BFF%n_max/)`, `_sincos_` if `BFF%lasym==1`. Note the project's runs set everything explicitly in the ini (see `PORT_PLAN.md` 3.1: `_sincos_`, M6 N16 etc.).

`exclude_mn_zero` is hard-coded: `.FALSE.` for X1 and X2, `.TRUE.` for LA (`mhd3d.F90:271-273`). In `transform_sfl.F90` it is `.FALSE.` or `.TRUE.` (GZ) but that module is out of scope.

**Integration-grid size** (`mhd3d.F90:248-249`, for `fac_nyq /= -1`):
```
mn_nyq(1) = 1 + fac_nyq*MAXVAL((/X1_mn_max(1),X2_mn_max(1),LA_mn_max(1)/))
mn_nyq(2) = 1 + fac_nyq*(MAXVAL((/X1_mn_max(2),X2_mn_max(2),LA_mn_max(2)/)) + hmap%n_max)
```
The same `mn_nyq` is passed to X1, X2 and LA (so `mn_IP` is equal for all three; `lambda_solve.F90:71` aborts if X1 and X2 differ). `fBase_init` aborts (with `InvalidParameterError`) if `mn_nyq(1) < 2*mn_max(1)+1` or `mn_nyq(2) < 2*mn_max(2)+1` (`fbase.F90:160-167`), i.e. `fac_nyq >= 2` is needed.

**Gotcha, sin_cos string matching** (`fbase.F90:174-184`): the test is `INDEX(TRIM(in), TRIM(map(k))) /= 0`, tried in the order `_sin_`, `_cos_`, `_sincos_`. `_sincos_` contains neither `_sin_` nor `_cos_` as a substring, so it is recognised. But the comment in `mhd3d.F90:227` says `_sin_cos_`; that string contains `_sin_` and would be silently accepted as `_SIN_`. The C port should do the same substring test in the same order (it is the reference behaviour), or at least not reject strings Fortran accepts.

---------------------------------------------------------------------------------------------------

## 4. Algorithms, routine by routine

Constants (`defines.FPP:115-131`):
```
_SIN_=1 _COS_=2 _SINCOS_=3
MN_ZERO=0  M_ODD=1  M_EVEN=2  M_ZERO=3  M_ODD_FIRST=4
DERIV_S=1  DERIV_S_S=2  DERIV_THET=2  DERIV_ZETA=3
DERIV_THET_THET=22  DERIV_THET_ZETA=23  DERIV_ZETA_ZETA=33
```
`DERIV_S==DERIV_THET==2` is not a problem because `deriv(1)` (radial) and `deriv(2)` (angular) are separate arguments in `base`.

### 4.1 `fBase_new` / `fBase_init(sf, mn_max_in(2), mn_nyq_in(2), nfp_in, sin_cos_in(8), exclude_mn_zero_in)` (`fbase.F90:109-125`, 131-394)

Steps, in order:
1. If `.NOT.test_called`, print a banner (148-155). Abort if already initialized (156-159).
2. Check `mn_nyq >= 2*mn_max+1` in both directions (160-167). Copy `mn_max, mn_nyq, mn_IP=mn_nyq(1)*mn_nyq(2), nfp, exclude_mn_zero` (169-173). Decode `sin_cos` (174-184).
3. Mode counts (196-216), with `mn_excl = 1 if exclude_mn_zero else 0`:
```
modes_sin = n_max                + m_max*(2*n_max+1)
modes_cos = (n_max+1) - mn_excl  + m_max*(2*n_max+1)
_SIN_    : modes=modes_sin           sin_range=(0,modes_sin)        cos_range=(0,0)           mTotal1D=m_max+1
_COS_    : modes=modes_cos           sin_range=(0,0)                cos_range=(0,modes_cos)   mTotal1D=m_max+1
_SINCOS_ : modes=modes_sin+modes_cos sin_range=(0,modes_sin)        cos_range=(modes_sin,modes) mTotal1D=2*(m_max+1)
```
   For `_SIN_`, `exclude_mn_zero` has no effect (m=n=0 sine does not exist).
4. MPI split of modes (219-223) and a warning if ranks > modes (225-232). With MPI off: `nRanks=1, myRank=0`, `modes_str=1, modes_end=modes`.
5. `fBase_alloc` (236, 401-425).
6. **Mode enumeration, `Xmn`** (238-264). `iMode=0`, sines first, then cosines. Stored value is `(m, n*nfp)`:
```
sine block (only if sin_range(2)-sin_range(1) == modes_sin):
    m=0 : n = 1..n_max
    m=1..m_max (outer) : n = -n_max..n_max (inner)
cosine block (only if cos_range(2)-cos_range(1) == modes_cos):
    mn_zero_mode = iMode+1 if mn_excl==0  (else stays -1; set to -1 at 252 before the cosine block)
    m=0 : n = mn_excl..n_max
    m=1..m_max (outer) : n = -n_max..n_max (inner)
```
   `n` is the inner loop, `m` outer. For `_SINCOS_`, cosine indices continue after the sine ones (`iMode` is not reset). The m=0 sine block excludes n<=0 (sin(-n z) = -sin(n z) is redundant, and n=0 is zero). The m=0 cosine block excludes n<0 (cos is even). Abort ("Problem in Xmn") if the final `iMode /= modes` (268).
   Example, `m_max=1, n_max=1, _SINCOS_, exclude=F`: sin = (0,1), (1,-1),(1,0),(1,1); cos = (0,0),(0,1),(1,-1),(1,0),(1,1) times nfp in the 2nd entry; `modes=9`, `sin_range=(0,4)`, `cos_range=(4,9)`, `mn_zero_mode=5`.
7. **`zero_odd_even`** (271-291) and **`snorm_base`** (292-297), one loop over `iMode=1..modes`, with `m=Xmn(1,iMode), n=Xmn(2,iMode)`:
```
m==0, n==0 : MN_ZERO        m==0, n/=0 : M_ZERO
m even (/=0): M_EVEN        m odd: M_ODD_FIRST if m==1 else M_ODD
snorm_base = 1/(TWOPI*TWOPI)   if m==0 and n==0 ;  else 2/(TWOPI*TWOPI)
```
   (The parity tests are on `m` only, and `n` here includes the `nfp` factor, which does not matter for `n==0`.) Both are independent of sin/cos. A sine mode can never be `MN_ZERO`. `zero_odd_even` is used by `mhd3d.F90:313-321` to define the axis boundary conditions (`BC_AXIS`) and the analytic axis parity in the solver. `snorm_base` is evaluated as `1.0_wp/(TWOPI*TWOPI)`: first the product `TWOPI*TWOPI`, then the division (C: `1.0/(TWOPI*TWOPI)`, `2.0/(TWOPI*TWOPI)`).
8. **Integration grid** (300-319), see 4.2.
9. **Basis on IP** (329-345), see 4.3.
10. **1D bases** (351-382), see 4.7.
11. `initialized=.TRUE.` (391); if `.NOT.test_called` call `fBase_test` (392-393). With the default `testlevel=-1` (`globals.F90:40`, set from the ini key `testlevel` in `rungvec.F90:93`), `fBase_test` sets `test_called=.TRUE.` (1288) and returns immediately (1289), so test code never runs and later constructions print no banner. The test suite (1271-1949) is a ready-made source of verification cases for the C port (mass-matrix orthogonality, round-trip `initDOF`/`evalDOF`, etc.).

### 4.2 Integration points (theta, zeta) and weights (`fbase.F90:300-319`)

```fortran
sf%d_thet = TWOPI/REAL(m_nyq,wp)
sf%d_zeta = TWOPI/REAL(n_nyq*nfp,wp)            ! integer product n_nyq*nfp first, then converted
thet_IP(mIP) = (REAL(mIP,wp)-0.5_wp)*sf%d_thet  ! mIP=1..m_nyq
zeta_IP(nIP) = (REAL(nIP,wp)-0.5_wp)*sf%d_zeta  ! nIP=1..n_nyq, uses d_zeta BEFORE the nfp scaling
i=0; DO nIP=1,n_nyq; DO mIP=1,m_nyq; i=i+1      ! theta fastest
  x_IP(1,i)=thet_IP(mIP); x_IP(2,i)=zeta_IP(nIP)
sf%d_zeta = sf%d_zeta*REAL(nfp,wp)               ! AFTER the points are set
```
- theta points cover `[0,2pi)` midpoints; zeta points cover one field period `[0,2pi/nfp)` midpoints (spacing `2pi/(n_nyq*nfp)`).
- The stored `d_zeta` is `(TWOPI/REAL(n_nyq*nfp))*REAL(nfp)`, which is `2pi/n_nyq` mathematically but **not bit-identical** to `TWOPI/REAL(n_nyq)` in general. Keep the two-step expression. The integration weight used everywhere is `d_thet*d_zeta` (e.g. `mhd3d_evalfunc.F90:132`, `fbase.F90:1252-1259`), i.e. it integrates over `[0,2pi] x [0,2pi]` (all `nfp` periods): the integrand is evaluated in one period and multiplied by `nfp`.
- Point index: `i = mIP + m_nyq*(nIP-1)` (1-based). A flat `y_IP(1:mn_IP)` is a column-major `(m_nyq, n_nyq)` array.

### 4.3 Pre-evaluation of basis on IP (`fbase.F90:329-345`)

For each sine mode `iMode in sin_range(1)+1 : sin_range(2)`, with `mm=REAL(Xmn(1,iMode),wp)`, `nn=REAL(Xmn(2,iMode),wp)` (nn contains nfp):
```fortran
base_IP      (:,iMode) =    SIN(mm*x_IP(1,:) - nn*x_IP(2,:))
base_dthet_IP(:,iMode) = mm*COS(mm*x_IP(1,:) - nn*x_IP(2,:))
base_dzeta_IP(:,iMode) =-nn*COS(mm*x_IP(1,:) - nn*x_IP(2,:))
```
Cosine modes, same argument `a = mm*theta - nn*zeta`:
```fortran
base_IP = COS(a);   base_dthet_IP = -mm*SIN(a);   base_dzeta_IP = nn*SIN(a)
```
The argument is `(mm*theta) - (nn*zeta)`, two products then one subtraction. `-mm*SIN(a)` is `(-mm)*SIN(a)` and gives the same bits as `-(mm*SIN(a))`. Each of the three arrays recomputes the argument and the trig function (compilers may or may not share it; the value is identical).

### 4.4 `fBase_eval_xn(sf, deriv, np, xn(2,np)) -> base_xn(1:np, modes)` (`fbase.F90:674-736`) and `fBase_eval(sf, deriv, x(2))` (657-668)

`eval` just calls `eval_xn(deriv,1,x)` and reshapes to `(modes)`. `eval_xn`, per mode `iMode` (loop over sine range, then cosine range) and per point (vectorised array expression), with `a = REAL(Xmn(1,i))*xn(1,:) - REAL(Xmn(2,i))*xn(2,:)`:

| deriv | sine | cosine |
|---|---|---|
| 0 | `SIN(a)` | `COS(a)` |
| `DERIV_THET` | `REAL(m)*COS(a)` | `-REAL(m)*SIN(a)` |
| `DERIV_ZETA` | `-REAL(n)*COS(a)` | `REAL(n)*SIN(a)` |
| `DERIV_THET_THET` | `-REAL(m**2)*SIN(a)` | `-REAL(m**2)*COS(a)` |
| `DERIV_THET_ZETA` | `REAL(m*n)*SIN(a)` | `REAL(m*n)*COS(a)` |
| `DERIV_ZETA_ZETA` | `-REAL(n**2)*SIN(a)` | `-REAL(n**2)*COS(a)` |

`m**2`, `m*n`, `n**2` are computed in INTEGER and then converted to double (exact; `n` includes nfp). Other `deriv`: abort (732). Output layout `base_xn(point, mode)`, point fastest.

### 4.5 `fBase_evalDOF_x(sf, x(2), deriv, DOFs(modes)) -> y` (`fbase.F90:875-893`)

`base_x = sf%eval(deriv,x)`; `y = DOT_PRODUCT(base_x, DOFs)`. `DOT_PRODUCT` is inlined by gfortran as a sequential loop `s=0; s+=a(k)*b(k), k=1..modes` (no reordering without `-ffast-math`/`-fassociative-math`); the C port must use the same ascending sequential sum starting at 0. Aborts if `SIZE(DOFs) /= modes`. Used by visualisation and `pygvec` for point lists, and by `base_evalDOF_x` (`base.F90:357-379`).

### 4.6 `fBase_evalDOF_xn(sf, np, xn, deriv, DOFs) -> y(1:np)` (`fbase.F90:899-918`)

`base_xn = eval_xn(deriv,np,xn)` then `__MATVEC_N(y,base_xn,DOFs)` which expands (`defines.FPP:145,159-161`) to
`CALL DGEMV('N', np, modes, 1.0_wp, base_xn, np, DOFs, 1, 0.0_wp, y, 1)`.
Summation order is inside DGEMV (BLAS-defined). With reference BLAS ('N' case): for each mode `j` (outer), for each point (inner) `y(i) += (alpha*x(j))*A(i,j)`; i.e. ascending over modes. OpenBLAS/MKL use blocked and SIMD kernels with other orders.

### 4.7 1D factors and `fBase_eval1d_thet` / `fBase_eval1d_zeta` (`fbase.F90:747-816`, 829-869; init copy at 351-382)

Tensor identity (comments at 340-350, 739-745):
```
sin(m t - n z) = sin(m t) cos(n z) - cos(m t) sin(n z) = a(i,1,m) b(1,n,j) + a(i,2,m) b(2,n,j),  a=(sin mt, -cos mt)
cos(m t - n z) = cos(m t) cos(n z) + sin(m t) sin(n z)                                       ,  a=(cos mt,  sin mt)
b(:,n,j) = (cos(n*nfp*z_j), sin(n*nfp*z_j))
```
Theta array `base1D_IPthet(1:m_nyq, 1:2, 1:mTotal1D)`, `mm=REAL(m,wp)`, `xm=thet_IP(mIP)`:
- sine part, index `1+m` (`m=0..m_max`), present if `sin_cos` is `_SIN_` or `_SINCOS_`: `(1) = SIN(mm*xm)`, `(2) = -COS(mm*xm)`; derivative array: `(1) = mm*COS(mm*xm)`, `(2) = mm*SIN(mm*xm)` (lines 351-361).
- cosine part, index `offset+1+m` with `offset = mTotal1D-(m_max+1)` (0 for `_COS_`, `m_max+1` for `_SINCOS_`), present if `_COS_` or `_SINCOS_`: `(1) = COS(mm*xm)`, `(2) = SIN(mm*xm)`; derivative `(1) = -mm*SIN(mm*xm)`, `(2) = mm*COS(mm*xm)` (362-370).
Zeta array `base1D_IPzeta(1:2, -n_max:n_max, 1:n_nyq)`, `nn=REAL(n*nfp,wp)` (INTEGER product first), `xn=zeta_IP(nIP)`: `(1,n,nIP)=COS(nn*xn)`, `(2,n,nIP)=SIN(nn*xn)`; derivative `(1)=-nn*SIN(nn*xn)`, `(2)=nn*COS(nn*xn)` (374-382).

`eval1d_thet(sf,deriv,nthet,thet)` returns `(nthet,2,mTotal1D)` and supports `deriv=0,1,2` (1D derivative order, **not** the DERIV_* codes): deriv 2 gives sine `(-mm*mm*SIN, mm*mm*COS)` and cosine `(-mm*mm*COS, -mm*mm*SIN)` (lines 797-810). `eval1d_zeta(sf,deriv,nzeta,zeta)` returns `(2,-n_max:n_max,nzeta)`; deriv 2 gives `(-nn*nn*COS, -nn*nn*SIN)` (862-864). Evaluation order `-mm*mm*SIN(x)` means `((-mm)*mm)*SIN(x)`. Aborts otherwise. The init-time copy at 351-382 uses the same expressions as `eval1d_*` deriv 0 and 1, so values are bit-identical.

### 4.8 `fBase_evalDOF_IP(sf, deriv, DOFs) -> y_IP(mn_IP)` (type-bound name `evalDOF_IP` -> `fBase_evalDOF_IP_tens`, `fbase.F90:78-79`, 1103-1162)

The dense version `fBase_evalDOF_IP` (1003-1028, DGEMV with `base_IP` etc.) is **not** bound to the type and never called by the solver. The bound routine is the tensor version. Steps:

1. Check `SIZE(DOFs)==modes` (abort otherwise, 1117).
2. Local automatic arrays (on the stack, per call, thread-private): `Amn(1:mTotal1D, -n_max:n_max)`, `Ctmp(1:m_nyq, 1:2, -n_max:n_max)`.
3. `offset = mTotal1D-(m_max+1)`. Zero the entries that have no mode (1122-1123): `Amn(1, -n_max:0) = 0` and, if `offset>0`, `Amn(offset+1, -n_max:0) = 0`. This covers m=0 with n<=0 for the sine block and the cosine block (for cosine with `exclude_mn_zero` the n=0 entry is also left at 0). All other entries are assigned in step 4.
4. Scatter DOFs into `Amn` (1126-1132), `n_idx = Xmn(2,iMode)/nfp` (exact integer division):
```fortran
DO iMode=sin_range(1)+1,sin_range(2): Amn(1+Xmn(1,iMode),        Xmn(2,iMode)/nfp)=DOFs(iMode)
DO iMode=cos_range(1)+1,cos_range(2): Amn(offset+1+Xmn(1,iMode), Xmn(2,iMode)/nfp)=DOFs(iMode)
```
5. `mTotal=mTotal1D`, `nTotal=2*n_max+1`.
6. Two DGEMM calls (1151-1158). With `deriv=0`: theta array `base1D_IPthet`, zeta array `base1D_IPzeta`. `DERIV_THET`: theta array `base1D_dthet_IPthet`, zeta array `base1D_IPzeta`. `DERIV_ZETA`: theta `base1D_IPthet`, zeta `base1D_dzeta_IPzeta`. Any other deriv: fall back to `y_IP = sf%evalDOF_xn(mn_IP, x_IP, deriv, DOFs)` (explicit trig + DGEMV, 4.6; this includes 22, 23, 33).

Exact DGEMM calls (expanded from `defines.FPP:220,242`; Fortran call `DGEMM(transa,transb,M,N,K,alpha,A,lda,B,ldb,beta,C,ldc)`), with `nyq1=m_nyq`, `nyq2=n_nyq`:

| # | Fortran line | Call |
|---|---|---|
| 1 | 1151/1154/1157 | `DGEMM('N','N', M=2*nyq1, N=nTotal, K=mTotal, alpha=1, A=base1D_(d)IPthet, lda=2*nyq1, B=Amn, ldb=mTotal, beta=0, C=Ctmp, ldc=2*nyq1)` |
| 2 | 1152/1155/1158 | `DGEMM('N','N', M=nyq1, N=nyq2, K=2*nTotal, alpha=1, A=Ctmp, lda=nyq1, B=base1D_(d)IPzeta, ldb=2*nTotal, beta=0, C=y_IP, ldc=nyq1)` |

Memory views: `base1D_IPthet(nyq1,2,mTotal)` is read as a `(2*nyq1) x mTotal` matrix (row = `i + nyq1*(d-1)`); `Amn` is `mTotal x nTotal`; `Ctmp(nyq1,2,nTotal)` is a `(2*nyq1) x nTotal` matrix in call 1 and a `nyq1 x (2*nTotal)` matrix in call 2 (column = `d + 2*(n+n_max)`, i.e. d fastest, then n); `base1D_IPzeta(2,nTotal,nyq2)` is a `(2*nTotal) x nyq2` matrix. So:
```
Ctmp(i,d,n) = SUM_{m'=1..mTotal} base1D_thet(i,d,m') * Amn(m',n)      (call 1, K index m' ascending in the BLAS sense)
y(i,j)      = SUM_{(n,d), d fastest} Ctmp(i,d,n) * base1D_zeta(d,n,j)  (call 2, K = 2*nTotal)
```
For `_SINCOS_` the K sum in call 1 runs over the sine rows (1..m_max+1), then the cosine rows; rows that carry no mode have `Amn=0` (but still take part in the sum). In call 2 the sum runs over all `n=-n_max..n_max` and `d=1,2` including zero-valued entries of Ctmp. Do not skip zeros: that would change rounding (adding `+0.0` is exact, but the BLAS blocking/FMA pattern changes with K, and for K-dependent kernels the partial-sum structure differs). Use the same `M,N,K` and ld as above.

Reference-BLAS 'N','N' order (for orientation only): `C(:,j) = beta*C(:,j)`, then for `l=1..K`: `temp=alpha*B(l,j)`, `C(i,j) += temp*A(i,l)` for all i. Older reference versions skip `l` when `B(l,j)==0`. Which BLAS the reference binary used (reference, OpenBLAS, MKL) must be fixed first, see section 10.

### 4.9 `fBase_evalDOF_xn_tens(sf, nthet, nzeta, thet(nthet), zeta(nzeta), deriv, DOFs) -> y(nthet*nzeta)` (`fbase.F90:933-997`)

Same as 4.8 but for arbitrary 1D point sets, with the 1D bases evaluated on the fly. Automatic arrays: `Amn`, `Ctmp(1:nthet,1:2,-n_max:n_max)`, `base1D_thet(1:nthet,1:2,1:mTotal1D)`, `base1D_zeta(1:2,-n_max:n_max,1:nzeta)`. The `deriv` mapping (971-994):

| deriv | `eval1d_thet` order | `eval1d_zeta` order |
|---|---|---|
| 0 | 0 | 0 |
| `DERIV_THET` | 1 | 0 |
| `DERIV_ZETA` | 0 | 1 |
| `DERIV_THET_THET` | 2 | 0 |
| `DERIV_THET_ZETA` | 1 | 1 |
| `DERIV_ZETA_ZETA` | 0 | 2 |

Other values abort (993). DGEMMs (995-996): call 1 `DGEMM('N','N', 2*nthet, nTotal, mTotal, 1, base1D_thet, 2*nthet, Amn, mTotal, 0, Ctmp, 2*nthet)`; call 2 `DGEMM('N','N', nthet, nzeta, 2*nTotal, 1, Ctmp, nthet, base1D_zeta, 2*nTotal, 0, y, nthet)`. Output `y(i + nthet*(j-1))`. Used in `pygvec` only.

### 4.10 `fBase_projectIPtoDOF_tens(sf, add, factor, deriv, y_IP(mn_IP), DOFs(modes))` (bound as `projectIPtoDOF`, `fbase.F90:80-82`, 1169-1237)

Transpose of 4.8: `DOFs <- (add ? DOFs : 0) + factor * (basis^T y_IP)`. Steps:
1. Check `SIZE(y_IP)==mn_IP` (1190). `mTotal=mTotal1D`, `nTotal=2*n_max+1`.
2. `deriv=0`: `Ctmp = y_IP * base1D_IPzeta^T` then `Amn = factor * base1D_IPthet^T * Ctmp` (1206-1207). `DERIV_THET`: zeta array `base1D_IPzeta`, theta array `base1D_dthet_IPthet` (1210-1211). `DERIV_ZETA`: zeta array `base1D_dzeta_IPzeta`, theta array `base1D_IPthet` (1213-1214). Other `deriv`: abort (1216-1217). Only 0, THET, ZETA are supported (no fallback).
3. Exact calls:

| # | Line | Call |
|---|---|---|
| 1 | 1206/1210/1213 | `DGEMM('N','T', M=nyq1, N=2*nTotal, K=nyq2, alpha=1, A=y_IP, lda=nyq1, B=base1D_(d)IPzeta, ldb=2*nTotal, beta=0, C=Ctmp, ldc=nyq1)` |
| 2 | 1207/1211/1214 | `DGEMM('T','N', M=mTotal, N=nTotal, K=2*nyq1, alpha=factor, A=base1D_(d)IPthet, lda=2*nyq1, B=Ctmp, ldb=2*nyq1, beta=0, C=Amn, ldc=mTotal)` |

   so `Ctmp(i,d,n) = SUM_{j=1..nyq2} y(i,j)*b(d,n,j)` (K = zeta points ascending) and `Amn(m',n) = factor * SUM_{k=1..2*nyq1} a(k,m')*Ctmp(k,n)` with `k = i + nyq1*(d-1)` (i fastest). `factor` is the BLAS `alpha` of call 2 (the scale is applied inside DGEMM, not after).
4. Copy back (1220-1236), `offset = mTotal1D-(m_max+1)`:
```fortran
add : DOFs(iMode) = DOFs(iMode) + Amn(1+Xmn(1,iMode), Xmn(2,iMode)/nfp)       (sine modes), then
      DOFs(iMode) = DOFs(iMode) + Amn(offset+1+Xmn(1,iMode), Xmn(2,iMode)/nfp) (cosine modes)
else: DOFs(iMode) = Amn(...)
```
   Because `beta=0` in the DGEMM and the accumulation is a separate step, `add=TRUE` computes `DOFs + (factor*sum)`, not `fma`-style `beta*DOFs + ...`. (The unused dense routines 1034-1088 do it with DGEMV `beta=radd`.)

Callers pass non-contiguous row slices, e.g. `F_X1_GP_IP(iGP,:)` (`mhd3d_evalfunc.F90:676-679`). Fortran makes a copy-in/copy-out of the `DOFs(1:modes)` explicit-shape dummy; in C use a strided access or a temporary. Four successive calls (add=F, T, T) accumulate into the same DOFs; the order of the three terms is `0 -> THET -> ZETA` as written at 676-678, 766-768, 820-821.

### 4.11 `fBase_initDOF(sf, g_IP(mn_IP), [thet_zeta_start(2)]) -> DOFs(modes)` (`fbase.F90:1243-1265`)

Projection (least squares via orthogonality, diagonal mass matrix) of point values onto the basis:
```fortran
IF no thet_zeta_start:
   CALL sf%projectIPtoDOF(.FALSE., sf%d_thet*sf%d_zeta, 0, g_IP, DOFs)       ! factor=(d_thet*d_zeta), deriv=0, tensor DGEMMs of 4.10
ELSE
   x_IP_shift(1,:) = x_IP(1,:) - x_IP(1,1) + thet_zeta_start(1)
   x_IP_shift(2,:) = x_IP(2,:) - x_IP(2,1) + thet_zeta_start(2)
   CALL sf%projectxntoDOF(.FALSE., d_thet*d_zeta, 0, mn_IP, x_IP_shift, g_IP, DOFs)   ! explicit path 4.12
DOFs(:) = snorm_base(:)*DOFs(:)
```
Valid because the points are equidistant and the basis is orthogonal on them (needs `mn_nyq >= 2*mn_max+1`). The shifted variant is for equidistant data that starts somewhere else (axis/boundary data). `x_IP_shift(:,i) = (x_IP(:,i) - x_IP(:,1)) + start` in that left-to-right order.

### 4.12 `fBase_projectxntoDOF(sf, add, factor, deriv, np, xn, yn, DOFs)` (`fbase.F90:1068-1088`) and dense `projectIPtoDOF` (1034-1062, unbound)

`base_xn = eval_xn(deriv,np,xn)` (4.4); `radd = 1.0 if add else 0.0`; then `__PAMATVEC_T(radd,DOFs,factor,base_xn,yn)` = `CALL DGEMV('T', np, modes, alpha=factor, base_xn, lda=np, yn, 1, beta=radd, DOFs, 1)`. Any `deriv` accepted by `eval_xn` works. (With `beta=0` reference DGEMV sets y to 0 first and does not read the old value.) The unbound dense `fBase_projectIPtoDOF` does the same with `base_IP`, `base_dthet_IP`, `base_dzeta_IP` for 0/THET/ZETA.

### 4.13 `fBase_change_base(sf, old_fBase, iterDim, old_data(:,:), sf_data(:,:))` (`fbase.F90:548-651`)

Copies Fourier coefficients from an old resolution to the new one; modes not in the old basis become 0, modes of the old basis that are not in the new one are dropped.
1. Checks (abort): `old_fBase%initialized`; `iterDim in {1,2}`; `SIZE(old_data,iterDim)==SIZE(sf_data,iterDim)`; `SIZE(old_data,3-iterDim)==old%modes`; `SIZE(sf_data,3-iterDim)==sf%modes` (564-580).
2. `sf%compare(old, cond(1:5))` (582): `cond(1)=ALL(mn_max equal)`, `cond(2)=nfp equal`, `cond(3)=modes equal`, `cond(4)=sin_cos equal`, `cond(5)=exclude_mn_zero equal` (512-538; `mn_nyq` is not compared). If all five hold: `sf_data=old_data` (585-587).
3. Else: abort if `nfp` differs (590-593). If `sin_cos` differs and neither is `_SINCOS_`: abort (595-601). (sin<->sincos and cos<->sincos are allowed.)
4. Maps from the old base (606-619): `modeMapSin(0:mn_max_old(1), -mn_max_old(2):mn_max_old(2)) = -1`, then `modeMapSin(Xmn(1,i), Xmn(2,i)/nfp) = i` for the old sine modes; same for cosine.
5. `sf_data = 0`. If the old basis has sine modes: loop `iMode` over the new sine range; `CYCLE` if `Xmn(1,iMode) > old%mn_max(1)` or `ABS(Xmn(2,iMode)/nfp) > old%mn_max(2)`; else copy `sf_data(:,iMode)=old_data(:,modeMapSin(m,n))` for `iterDim=1`, or `sf_data(iMode,:)=old_data(modeMapSin(m,n),:)` for `iterDim=2`. Same for cosine (630-646). This is a pure copy; there is no arithmetic and nothing to match in rounding.
6. **Hazard**: the guards test the range only, not whether the map entry is `-1`. If the new base has the m=n=0 cosine mode but the old one was built with `exclude_mn_zero=TRUE` (`modeMapCos(0,0)=-1`), the code reads `old_data(:, -1)` out of bounds. That cannot happen with the three bases used in `mhd3d` (X1/X2 never exclude, LA always excludes, consistently), but the C port should guard it (treat `-1` as "stays 0").

### 4.14 `base` routines (`base.F90`)

**`base_new(sf, deg, continuity, grid, degGP, mn_max, mn_nyq, nfp, sin_cos, exclude_mn_zero)`** (65-95): allocates `sf`, `sbase_new(sf%s,...)`, `sf%f = t_fBase(...)` (calls `fBase_init`), sets `initialized`. Calls `Base_test` if `.NOT.test_called` (at default `testlevel=-1` it returns at once, 385-392).

**`base_free`** (102-117) frees `s` only; `f` is freed by the type's `FINAL fBase_free`. **`base_copy`** (124-138): `sf%s%copy`, `sf%f%copy` (init with the same parameters, `fBase_copy` 473-505). **`base_compare`** (144-161): `s%compare` and `f%compare`, both must be same.

**`base_change_base(sf, old_base, old_data(old_nBase, old_modes), sf_data(nBase, modes))`** (167-184):
```fortran
REAL(wp) :: tmp(old_base%s%nBase, sf%f%modes)
CALL sf%f%change_base(old_base%f, 1, old_data, tmp)      ! iterate over radial index (dim 1), change the modes in dim 2
CALL sf%s%change_base(old_base%s, 2, tmp, sf_data)        ! change radial resolution along dim 1, iterate over modes (dim 2)
```
Fourier change first (pure copy), then radial change (sbase module, may involve interpolation: not in this note).

**`base_evalDOF(sf, deriv(2), DOFs(nBase,modes), y_IP_GP(mn_IP, nGP_str:nGP_end))`** (191-266). `deriv(1)=0` or `DERIV_S` radial; `deriv(2)` in `{0, DERIV_THET, DERIV_ZETA}` (others fall to `evalDOF_IP` default = explicit path). Two stages:
1. Radial (`y_tmp(nGP_str:nGP_end, modes)`, 226-248), loops in this nesting order, OMP-parallel over `iMode`:
```fortran
!$OMP PARALLEL DO SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(iMode,iElem,j,i)
DO iMode=1,modes
  DO iElem=nElems_str,nElems_end
    j = base_offset(iElem);  i = (iElem-1)*(degGP+1)+1
    y_tmp(i:i+degGP,iMode) = MATMUL( base_GP(0:degGP,0:deg,iElem), DOFs(j:j+deg,iMode) )       ! deriv(1)=0
    ! DERIV_S: base_ds_GP in place of base_GP
```
   `MATMUL` of a `(degGP+1) x (deg+1)` matrix and a vector (gfortran's `matmul`, either inlined or the library `matmul_r8`, depending on flags/sizes; not BLAS unless `-fexternal-blas` is used; check the reference build) so the summation order is implementation-defined. The C port should do `y(g) = sum_{k=0..deg} B(g,k)*c(k)` with ascending `k`; verify against dumps. If `deriv(1)` is neither 0 nor `DERIV_S`, `y_tmp` stays uninitialised (no `CASE DEFAULT`).
2. Angular, OMP-parallel over `iGP` (254-259):
```fortran
!$OMP PARALLEL DO SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(iGP)
DO iGP=nGP_str,nGP_end
  y_IP_GP(:,iGP) = sf%f%evalDOF_IP(deriv(2), y_tmp(iGP,:))
```
   `y_tmp(iGP,:)` is a strided row; the Fortran compiler passes a temporary copy. `evalDOF_IP` is `fBase_evalDOF_IP_tens` (4.8).

**`base_evalDOF_all(sf, DOFs, y_IP_GP, dy_dthet_IP_GP, dy_dzeta_IP_GP)`** (273-350; the three outputs are `OPTIONAL`): the radial stage as above with `base_GP` only, once; then up to three separate OMP loops over `iGP`, each calling `evalDOF_IP(0, ...)`, `evalDOF_IP(DERIV_THET, ...)`, `evalDOF_IP(DERIV_ZETA, ...)` on the same `y_tmp(iGP,:)` (323-344). Used for X1, X2 (value, d/dtheta, d/dzeta; `mhd3d_evalfunc.F90:279-289`) and LA (only the two derivatives, 390). The per-iGP results do not depend on each other.

**`base_evalDOF_x(sf, x(3)=(s,theta,zeta), deriv(2), DOFs(nBase,modes)) -> y`** (357-379):
```fortran
DO iMode=1,modes: y_tmp(iMode) = sf%s%evalDOF_s(x(1), deriv(1), DOFs(:,iMode))
y = sf%f%evalDOF_x(x(2:3), deriv(2), y_tmp)       ! 4.5: eval + DOT_PRODUCT
```

---------------------------------------------------------------------------------------------------

## 5. External calls

| Where | Call | Notes |
|---|---|---|
| `fbase.F90` 995-996, 1151-1158 | `DGEMM('N','N',...)` | exact arguments in 4.8, 4.9 |
| `fbase.F90` 1206-1214 | `DGEMM('N','T',...)`, `DGEMM('T','N',...)` | exact arguments in 4.10 |
| `fbase.F90` 916, 1018-1024 | `DGEMV('N', np, modes, 1.0, A, np, x, 1, 0.0, y, 1)` | 4.6 (`evalDOF_xn`; `evalDOF_IP` default branch via `evalDOF_xn`). The dense `fBase_evalDOF_IP` (1018-1024) is unbound |
| `fbase.F90` 1053-1057, 1087 | `DGEMV('T', np_or_mn_IP, modes, factor, A, lda=np_or_mn_IP, x, 1, radd, y, 1)` | 4.12 |
| `base.F90` 234, 245, 315 | Fortran intrinsic `MATMUL` | radial stage (4.14) |
| `fbase.F90` 893 | `DOT_PRODUCT` | sequential sum (4.5) |
| everywhere | `SIN`, `COS` (double) | glibc `libm` through gfortran; the C port must use the same libm (and not `-ffast-math`, which could switch to vector `libmvec` variants with slightly different results) |
| `globals.F90:34` | `ACOS(-1.0_wp)` for `PI` | `acos(-1.0)` in C gives the same double as `M_PI` on IEEE platforms; use `acos(-1.0)` to be safe |

BLAS macros in `defines.FPP:145-245`: all `__DGEMM_*`/`__MATVEC_*` macros expand to a direct BLAS call with `ld` equal to the leading dimension of the *viewed* matrix (so the 1D arrays are reinterpreted as 2D without copying). No `LAPACK` call and no `linalg.F90` routine is used by `fbase`/`base`. Intrinsic with non-obvious semantics: `INDEX(string, substring)` for the `sin_cos` decode (3); integer division `Xmn(2,i)/nfp` is exact (n*nfp divided by nfp); `MOD(m,2)`; `MERGE`.

---------------------------------------------------------------------------------------------------

## 6. OpenMP regions, reductions, thread-count dependence

- `fbase.F90` itself has no active OpenMP directive (the only one, at 321 and 327, is commented out with `!!`). Its routines are re-entrant: all working arrays (`Amn`, `Ctmp`, `base1D_*` temporaries, `y`) are automatic arrays on the caller's stack and the type is read-only after init.
- `base.F90`: three-plus parallel loops, all `SCHEDULE(STATIC) DEFAULT(SHARED)` with the loop index private (lines 228-237, 239-248, 254-259 in `base_evalDOF`; 309-318, 323-328, 331-336, 339-344 in `base_evalDOF_all`). The radial loops are parallel over `iMode` (inner loop over `iElem` is sequential), the angular loops are parallel over `iGP`. There are no reductions and no shared writes: each thread writes disjoint columns of `y_tmp` or `y_IP_GP`.
- Callers (outside this note) place `projectIPtoDOF` inside `!$OMP PARALLEL DO ... PRIVATE(iGP,w_GP_IP)` over `iGP` (`mhd3d_evalfunc.F90:672-681`); each iteration writes its own row `F_X1_GP_IP(iGP,:)`.
- **Thread-count dependence**: the result of each output element is computed by exactly one thread with fixed loop bounds and a fixed sequence of BLAS calls, so it does not depend on `OMP_NUM_THREADS`, provided the BLAS gives the same result for the same call regardless of the surrounding thread team. This holds for reference BLAS and for OpenBLAS built with `USE_OPENMP` when called inside a parallel region (it then runs single-threaded); a *threaded* BLAS called from the *serial* parts (`initDOF` at start, hmap setup) may split work differently. The sums that do depend on thread count are the `REDUCTION(+:...)` clauses in `mhd3d_evalfunc.F90` (451-461, 518-537) that use `d_thet*d_zeta`, `w_GP` and are in other modules.
- C port: parallelise over `iMode` (radial stage) and over `iGP` (angular stage) exactly as above; keep each `iGP` call's BLAS single-threaded (`openblas_set_num_threads(1)` or a sequential BLAS) to preserve rounding and to avoid oversubscription (project runs use `OMP_NUM_THREADS` 1-2, see `PORT_PLAN.md` 3.1).

---------------------------------------------------------------------------------------------------

## 7. Global / module state, SAVE variables, initialisation order

- `fbase.F90` module variables: `sin_cos_map(3) = ("_sin_   ","_cos_   ","_sincos_")` (`CHARACTER(8)`, public, 95-97) and `LOGICAL, PRIVATE :: test_called = .FALSE.` (99). `base.F90`: `LOGICAL :: test_called = .FALSE.` (55). Module variables with initialisers are implicitly `SAVE`d. `test_called` only controls the banner and the self-test (4.1 step 11); it has no numerical effect. After the first `fBase_init`, with `testlevel<=0` it stays `.TRUE.`.
- `t_fBase` has no `SAVE` fields; `initialized=.FALSE.` default component initialisation; `FINAL :: fBase_free` (73) runs when a `t_fBase` is deallocated or goes out of scope (function results and temporaries too; `fBase_free` returns immediately if `.NOT.initialized`).
- Globals used: `myRank`, `nRanks` (`globals.F90:46-47`, 0 and 1 if MPI is off), `MPIRoot` (`.TRUE.`), `testlevel` (-1), `testdbg`, `nfailedMsg`, `nTestCalled`, `testUnit`.
- Initialisation order: `InitMHD3D` reads parameters (4 above), creates `sgrid`, then `base_new(X1_base)`, `base_new(X2_base)`, `base_new(LA_base)` (`mhd3d.F90:271-273`), then `hmap_new_auxvar(hmap, X1_base%f%zeta_IP, ...)` (275). `X1_base%f%zeta_IP` is therefore consumed by the hmap setup and must be available right after `base_new`. In `hmap_axisNB` an independent `fb_hat` fbase is built (`hmap_axisNB.F90:196`), before the main bases.
- `t_base` assignment `sf%f = t_fBase(...)` (`base.F90:90`) is an intrinsic assignment of a derived type with allocatable components (deep copy of all arrays), after which the temporary function result is finalised. Nothing aliases, so the C port can initialise in place.

---------------------------------------------------------------------------------------------------

## 8. Porting notes for C and suggested C API

### 8.1 Rules that keep rounding identical

1. Compile with `-O2 -ffp-contract=off` (as in `PORT_PLAN.md` 4), no `-ffast-math`. Check how the reference binary was compiled: if it used `-march=native` with FMA contraction, `mm*theta - nn*zeta` in 4.3/4.4/4.7 may have been fused, and the plain C translation will differ in the last bit of the argument (and therefore of `sin`/`cos` for large arguments).
2. Reproduce the expression forms: argument `a = (m*theta) - (n*zeta)` with `m`,`n` as doubles converted from the integers; `d_zeta = (TWOPI/(double)(n_nyq*nfp))*(double)nfp` after the zeta points are generated with the unscaled `d_zeta`; `thet_IP = ((double)mIP - 0.5)*d_thet`; `snorm_base = 2.0/(TWOPI*TWOPI)`.
3. Use the same BLAS as the reference build for the four DGEMM shapes of 4.8-4.10 and the two DGEMV shapes of 4.6/4.12. Call the Fortran symbols `dgemm_`/`dgemv_` from C with the same `M,N,K,ld` values. Do not replace them with hand loops unless the reference BLAS is the netlib one (then a loop can be made to match, see 4.8).
4. Keep zero entries in `Amn`/`Ctmp` (no sparsity shortcuts). Keep `K` lengths: `mTotal1D`, `2*n_max+1` doubled, `2*m_nyq`, `n_nyq`.
5. `DOT_PRODUCT` and `SUM` -> plain ascending loops.
6. Memory layout: use column-major with explicit index macros (`PORT_PLAN.md` 4). Treat `Amn(m', n)` as `Amn[(m'-1) + mTotal*(n+n_max)]`; `Ctmp(i,d,n)` as `Ctmp[(i-1) + nyq1*((d-1) + 2*(n+n_max))]`; `base1D_IPthet(i,d,m')` as `[(i-1) + nyq1*((d-1) + 2*(m'-1))]`; `base1D_IPzeta(d,n,j)` as `[(d-1) + 2*((n+n_max) + nTotal*(j-1))]`; `x_IP(c,i)` as `[(c-1)+2*(i-1)]`; `Xmn(c,i)` as `[(c-1)+2*(i-1)]`.
7. The explicit-trig derivative cases (22, 23, 33) go through `eval_xn` + DGEMV, not through the tensor product (4.8 fallback). Reproduce both paths.

### 8.2 Suggested C API (0-based `iMode` in the C arrays; the stored `Xmn` values are the same as Fortran)

```c
/* fbase.h */
enum { GV_SIN = 1, GV_COS = 2, GV_SINCOS = 3 };
enum { GV_MN_ZERO = 0, GV_M_ODD = 1, GV_M_EVEN = 2, GV_M_ZERO = 3, GV_M_ODD_FIRST = 4 };
enum { GV_DERIV_S = 1, GV_DERIV_THET = 2, GV_DERIV_ZETA = 3,
       GV_DERIV_THET_THET = 22, GV_DERIV_THET_ZETA = 23, GV_DERIV_ZETA_ZETA = 33 };

typedef struct {
  int mn_max[2], mn_nyq[2], mn_IP, nfp, sin_cos, exclude_mn_zero;
  int modes, sin_range[2], cos_range[2], mn_zero_mode, mTotal1D;
  double d_thet, d_zeta;
  int    *Xmn;            /* (2,modes)  col-major: Xmn[0+2*i]=m, Xmn[1+2*i]=n*nfp   */
  int    *zero_odd_even;  /* (modes)                                               */
  double *x_IP;           /* (2,mn_IP)                                             */
  double *thet_IP;        /* (mn_nyq[0])                                           */
  double *zeta_IP;        /* (mn_nyq[1])                                           */
  double *base_IP, *base_dthet_IP, *base_dzeta_IP;      /* (mn_IP,modes)           */
  double *snorm_base;     /* (modes)                                               */
  double *base1D_IPthet, *base1D_dthet_IPthet;          /* (m_nyq,2,mTotal1D)      */
  double *base1D_IPzeta, *base1D_dzeta_IPzeta;          /* (2,2*n_max+1,n_nyq), n index shifted by n_max */
} fbase_t;

int  fbase_init(fbase_t *sf, const int mn_max[2], const int mn_nyq[2], int nfp,
                const char *sin_cos /* "_sin_","_cos_","_sincos_" (substring test as in Fortran) */,
                int exclude_mn_zero);                       /* returns 0 or an error code, no abort */
void fbase_free(fbase_t *sf);
int  fbase_compare(const fbase_t *a, const fbase_t *b, int cond[5]);          /* returns all-equal */
int  fbase_change_base(const fbase_t *sf, const fbase_t *old, int iterDim,
                       const double *old_data, int old_ld1, int old_ld2,
                       double *sf_data, int sf_ld1, int sf_ld2);

/* point evaluation, explicit trig (4.4-4.6) */
void fbase_eval_xn(const fbase_t *sf, int deriv, int np, const double *xn /*(2,np)*/, double *base_xn /*(np,modes)*/);
double fbase_evalDOF_x(const fbase_t *sf, const double x[2], int deriv, const double *dofs);
void fbase_evalDOF_xn(const fbase_t *sf, int np, const double *xn, int deriv, const double *dofs, double *y);

/* tensor path (4.7-4.10); y has nthet*nzeta entries, theta fastest */
void fbase_eval1d_thet(const fbase_t *sf, int deriv1d, int nthet, const double *thet, double *out /*(nthet,2,mTotal1D)*/);
void fbase_eval1d_zeta(const fbase_t *sf, int deriv1d, int nzeta, const double *zeta, double *out /*(2,nTotal,nzeta)*/);
void fbase_evalDOF_xn_tens(const fbase_t *sf, int nthet, int nzeta, const double *thet, const double *zeta,
                           int deriv, const double *dofs, double *y);
void fbase_evalDOF_IP(const fbase_t *sf, int deriv, const double *dofs, double *y_IP);   /* y_IP[mn_IP] */

/* projection (4.10-4.12). dofs is read/written; add=0 overwrites */
void fbase_projectIPtoDOF(const fbase_t *sf, int add, double factor, int deriv, const double *y_IP, double *dofs);
void fbase_projectxntoDOF(const fbase_t *sf, int add, double factor, int deriv, int np, const double *xn,
                          const double *yn, double *dofs);
void fbase_initDOF(const fbase_t *sf, const double *g_IP, const double *thet_zeta_start /*NULL or [2]*/, double *dofs);

/* base.h : needs the radial module (sbase) */
typedef struct { sbase_t *s; fbase_t f; } base_t;
int  base_init(base_t *sf, /* sbase args */ ..., const int mn_max[2], const int mn_nyq[2], int nfp,
               const char *sin_cos, int exclude_mn_zero);
void base_free(base_t *sf);
void base_change_base(const base_t *sf, const base_t *old, const double *old_data, double *sf_data);
void base_evalDOF(const base_t *sf, const int deriv[2], const double *dofs /*(nBase,modes)*/,
                  double *y_IP_GP /*(mn_IP, nGP_str:nGP_end)*/);
void base_evalDOF_all(const base_t *sf, const double *dofs, double *y, double *dy_dthet, double *dy_dzeta /*any may be NULL*/);
double base_evalDOF_x(const base_t *sf, const double x[3], const int deriv[2], const double *dofs);
```
Work-array policy: `fbase_evalDOF_IP` and `fbase_projectIPtoDOF` need `Amn (mTotal1D*nTotal)` and `Ctmp (m_nyq*2*nTotal)` doubles. Allocate them on the stack for small sizes or pass a per-thread workspace (`fbase_ws_t`); the Fortran version has per-call automatic arrays and no shared state. Do not share one workspace between threads. `fbase_projectIPtoDOF` must accept a strided `dofs` (row of `F(nGP,modes)`) through a gather/scatter, or the caller should lay out `F` with modes fastest at the C level only after the comparison harness passes (Phase 6).

Minimal GPU/later-optimisation note: the whole angular stage is `y_IP_GP(:,iGP) = (B_thet ⊗ B_zeta) applied to y_tmp(iGP,:)`, i.e. a batched pair of GEMMs over `iGP`; all `iGP` use the same `base1D_*` matrices. That is the place to batch later, but only after the exact-order version matches.

---------------------------------------------------------------------------------------------------

## 9. Dump points for verification

For a patched Fortran copy (`~/gvec_dbg`), dump in binary (column-major, `wp`) with the names below; the same names in C. "per base" = for `X1`, `X2`, `LA`.

| # | File:line (after the statement) | Routine | Variable | Shape | Purpose |
|---|---|---|---|---|---|
| 1 | `fbase.F90:268` | `fBase_init` | `modes, sin_range, cos_range, mn_zero_mode, mTotal1D` | scalars/2 ints | counts |
| 2 | `fbase.F90:268` | `fBase_init` | `Xmn` | `(2,modes)` int | mode order |
| 3 | `fbase.F90:297` (end of mode loop) | `fBase_init` | `zero_odd_even`, `snorm_base` | `(modes)` | |
| 4 | `fbase.F90:319` | `fBase_init` | `d_thet, d_zeta`, `thet_IP`, `zeta_IP`, `x_IP` | scalars, `(m_nyq)`, `(n_nyq)`, `(2,mn_IP)` | grid and weights, bit-compare |
| 5 | `fbase.F90:345` | `fBase_init` | `base_IP`, `base_dthet_IP`, `base_dzeta_IP` | `(mn_IP,modes)` | trig values |
| 6 | `fbase.F90:382` | `fBase_init` | `base1D_IPthet`, `base1D_dthet_IPthet` | `(m_nyq,2,mTotal1D)` | 1D factors |
| 7 | `fbase.F90:382` | `fBase_init` | `base1D_IPzeta`, `base1D_dzeta_IPzeta` | `(2,-n_max:n_max,n_nyq)` | |
| 8 | `fbase.F90:1132` | `fBase_evalDOF_IP_tens` | `Amn` (input DOFs scattered) | `(mTotal1D,-n_max:n_max)` | scatter check (dump for deriv=0 call) |
| 9 | `fbase.F90:1151` (after DGEMM 1) | `fBase_evalDOF_IP_tens` | `Ctmp` | `(m_nyq,2,-n_max:n_max)` | intermediate |
| 10 | `fbase.F90:1152` | `fBase_evalDOF_IP_tens` | `y_IP` for deriv=0, THET, ZETA | `(mn_IP)` | result; also dump inputs `DOFs` |
| 11 | `fbase.F90:1206` | `fBase_projectIPtoDOF_tens` | `Ctmp` | `(m_nyq,2,-n_max:n_max)` | after DGEMM 1 |
| 12 | `fbase.F90:1207` | `fBase_projectIPtoDOF_tens` | `Amn` | `(mTotal1D,-n_max:n_max)` | after DGEMM 2 |
| 13 | `fbase.F90:1236` | `fBase_projectIPtoDOF_tens` | `DOFs` out (with `add`, `factor`, `deriv` and `y_IP` in) | `(modes)` | |
| 14 | `fbase.F90:1264` | `fBase_initDOF` | `DOFs` after `snorm_base` (inputs `g_IP`) | `(modes)` | `X1_a`, `X2_a` init at `mhd3d.F90:887-888`, `hmap_axisNB.F90:291` |
| 15 | `base.F90:248` | `base_evalDOF` / `base_evalDOF_all` (line 318) | `y_tmp` | `(nGP_str:nGP_end, modes)` | radial stage, per base |
| 16 | `base.F90:259`, `326`, `334`, `342` | `base_evalDOF(_all)` | `y_IP_GP`, `dy_dthet_IP_GP`, `dy_dzeta_IP_GP` | `(mn_IP, nGP)` | for X1, X2, LA at the call sites `mhd3d_evalfunc.F90:279, 287, 390` |
| 17 | `mhd3d_evalfunc.F90:679` (after the 4 projections) | caller, for context | `F_X1_GP_IP`, `F_X1ds_GP_IP` (and X2) | `(nGP,modes)` | exercises `projectIPtoDOF` with `add` and `factor=w_GP*d_thet*d_zeta` |
| 18 | `fbase.F90:650` (before `DEALLOCATE`) | `fBase_change_base` | `sf_data` | as passed | restart / stage change |

Also useful: run the Fortran self-test (`testlevel=1` or `2` in the ini, `fbase.F90:1271-1949`, `base.F90:385-567`) once to confirm the reference build passes, and port the same checks as C unit tests (orthogonality 102/1021, round trip 201-2xx, `change_base` 121-122).

---------------------------------------------------------------------------------------------------

## 10. Open questions

1. **Which BLAS does the reference binary use** (`~/gvec_build/bin/gvec`, `~/gvec_opt/bin/gvec_serial`): netlib reference, OpenBLAS (threaded or not), or MKL? The DGEMM/DGEMV results in 4.8-4.12 depend on it at the last-bit level. The C build should link the same library, or the comparison tolerance has to absorb the difference.
2. **Fortran compile flags** of the reference: `-O2` vs `-O3`, `-march=native`/FMA, `-ffast-math`, `-fexternal-blas`? These decide whether `mm*x - nn*z` is fused and whether `MATMUL` (base.F90:234, 245, 315) calls BLAS.
3. **`MATMUL` summation order** in the radial stage of `base_evalDOF(_all)`: inline loop or `matmul_r8` library? The ordering over `k=0..deg` (6 terms for degree 5) must be confirmed by a dump (#15 in section 9).
4. **`fBase_change_base` out-of-bounds read** (4.13, point 6) when old and new differ in `exclude_mn_zero` for a cosine/sincos base: should the C port abort, or return 0 for the missing mode? Fortran reads `old_data(:,-1)`.
5. **`sin_cos` string matching**: keep the Fortran substring semantics (`"_sin_cos_"` accepted as `_SIN_`), or reject it? The default (accept) is the bit-compatible choice.
6. **`hmap_axisNB`** builds its own `t_fBase((/0,n_max/),(/1,nzeta/),nfp,"_sincos_",.FALSE.)` with `mn_nyq(1)=1` (`hmap_axisNB.F90:196`): this is a degenerate theta grid (one point at theta=pi). The tensor and explicit paths both work for it. Confirm with the hmap owner which hmap ids need it (the project uses `which_hmap=21`, `PORT_PLAN.md` 3.1) and whether `initDOF` with `thet_zeta_start` (the `projectxntoDOF` branch) is hit there (line 291: yes).
7. **`whichRank`** is declared but never allocated or used; `offset_modes`, `modes_str/end` are set but unused by `fbase`/`base`. MPI is out of scope; the C struct omits them.
8. **Python interface needs**: `pygvec/state.F90` uses `evalDOF_xn`, `evalDOF_x`, `evalDOF_xn_tens` with all six derivative codes. If the C backend must serve `evaluate_base_*`, these must be ported with the same fallback structure (4.4-4.9), not only the solver-core routines.
9. **`fBase_test` first-call behaviour**: `test_called` stays `.TRUE.` after the first init when `testlevel<=0` (4.1 step 11, 7). Only the banner is affected. Confirmed by reading, not by a run.
