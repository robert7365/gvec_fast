# Design note: coordinate map `hmap` (ids 21 and 20)

Upstream pinned at `gvec_c/upstream/COMMIT` = 525f6491235dcfa08af5844019704edd77861cb5.
All paths are relative to `gvec_c/upstream/src/` unless stated. Line numbers refer to that commit.
Abbreviations: `F` = Fortran, `axisNB` = `hmap/hmap_axisNB.F90` (id 21, 1807 lines), `frenet` = `hmap/hmap_frenet.F90` (id 20, 1683 lines), `c_hmap` = `hmap/c_hmap.F90`, `fbase` = `base/fbase.F90`.

Important correction to `PORT_PLAN.md` (line 35, line 111): id 21 is **not** in `hmap_frenet.F90`. It is in `hmap_axisNB.F90`, selected at `hmap/hmap.F90:87`. `hmap_frenet.F90` holds id 20 only.

---

## 1. Purpose, abstract interface, callers

### 1.1 Purpose

`hmap` is the fixed map h: (q1, q2, zeta) -> (x, y, z). q1 = X1 and q2 = X2 are the two in-plane coordinates of the solution (they are the unknowns of the minimizer), zeta is the toroidal curve parameter, theta never enters h. The minimizer needs, per point, the Jacobian Jh, the covariant metric G_ij = (dx/dq^i).(dx/dq^j) contracted with the (theta,zeta) derivatives of X1, X2, and the q1/q2-derivatives of these (for the force). The map is "linear in (q1,q2)" in both ids, so G_11, G_12, G_22 do not depend on q1,q2 and several derivative outputs are exactly 0.

Type `c_hmap` (`c_hmap.F90:23-64`) has fields `which_hmap` (INTEGER, set by the factory after construction, `hmap.F90:94`), `nfp=-1` (default "unused"), `n_max=0` (max toroidal mode of the map; used by the caller to size the integration grid, see 1.4). Type `c_hmap_auxvar` (`c_hmap.F90:66-69`) has `zeta`, `do_2nd_der`.

### 1.2 Deferred procedures (`c_hmap.F90:72-197`), all must be implemented by id 20 and id 21

| Procedure | Signature (Fortran) | Meaning |
|---|---|---|
| `eval_all` (`:74-89`) | `(sf, ndims(3), dim_zeta, xv(ndims(dim_zeta)), q1,q2,dX1_dt,dX2_dt,dX1_dz,dX2_dz, OUT: Jh,g_tt,g_tz,g_zz, Jh_dq1,g_tt_dq1,g_tz_dq1,g_zz_dq1, Jh_dq2,g_tt_dq2,g_tz_dq2,g_zz_dq2, g_t1,g_t2,g_z1,g_z2,Gh11,Gh22)` | Batch evaluation. All 6 inputs and 18 outputs are REAL(wp) arrays of shape `(ndims(1),ndims(2),ndims(3))`. `dim_zeta` in {1,2,3} says which array dimension is the zeta dimension; `xv(k)` is the auxvar belonging to zeta index k along that dimension. |
| `eval` (`:95`) | `(sf, q_in(3)) -> x_out(3)` | Position x(q1,q2,zeta). |
| `eval_dxdq` (`:107`) | `(sf, q_in(3), q_vec(3)) -> dxdq(3)` | Directional derivative sum_k (dx/dq^k) q_vec^k at q_in. |
| `get_dx_dqi` (`:119`) | `(sf,q_in, OUT dx_dq1(3),dx_dq2(3),dx_dq3(3))` | The three tangent vectors. |
| `get_ddx_dqij` (`:132`) | `(sf,q_in, OUT ddx_dq11,ddx_dq12,ddx_dq13,ddx_dq22,ddx_dq23,ddx_dq33 (each 3))` | Second derivatives d2x/(dq^i dq^j), i<=j. |
| `eval_Jh` (`:148`) | `(sf,q_in) -> Jh` | Jacobian of h (signed, see 4). |
| `eval_Jh_dq` (`:159`) | `(sf,q_in,q_vec) -> sum_k q_vec^k dJh/dq^k` (k=1,2,3) | Includes the zeta derivative (k=3) via q_vec(3). |
| `eval_gij` (`:173`) | `(sf,qL(3),q_G(3),qR(3)) -> qL_i G_ij qR_j` | G is evaluated at q_G=(q1,q2,zeta). |
| `eval_gij_dq` (`:189`) | `(sf,qL,q_G,qR,q_vec) -> sum_k q_vec^k qL_i dG_ij/dq^k qR_j` | k=1,2,3. |

Procedures with a default implementation in `c_hmap` (`c_hmap.F90`, lines ~200-520), which both ids partly override:
`eval_aux(q1,q2,xv)`, `eval_dxdq_aux(q1,q2,q1_vec,q2_vec,q3_vec,xv)`, `eval_Jh_aux(q1,q2,xv)`, `eval_Jh_dq_aux(q1,q2,q1v,q2v,q3v,xv)`, `eval_gij_aux(qL1,qL2,qL3,q1,q2,qR1,qR2,qR3,xv)`, `eval_gij_dq_aux(qL1..qL3,q1,q2,qR1..qR3,q1v,q2v,q3v,xv)`, `get_dx_dqi_aux(q1,q2,xv,...)`, `get_ddx_dqij_aux(q1,q2,xv,...)`. The default builds `q=(q1,q2,xv%zeta)` and calls the pointwise routine. Both ids override every one of them (`hmap_axisNB.F90:76-92`, `hmap_frenet.F90:78-95`) to use the precomputed `xv` fields instead. The `*_aux_all` variants (`c_hmap.F90`, e.g. `hmap_eval_aux_all`) are NOT overridden: they are `!$OMP PARALLEL DO SCHEDULE(STATIC)` loops over `i=1,np` calling `eval_aux(q1(i),q2(i),xv(i))`. I found no caller of any `*_aux_all` in the repo (grep over `src/`).

Additional type-bound procedures: axisNB `eval_TNB` (`hmap_axisNB.F90:96`, routine at `:1254`); frenet `eval_X0` (`hmap_frenet.F90:98`, routine at `:1172`) and `sigma` (`:99`, routine at `:573`).

### 1.3 Factory (`hmap/hmap.F90`)

* `hmap_new(sf, which_hmap [,hmap_in])` (`:48-101`). `SELECT CASE(which_hmap)` at `:69`: 1 -> RZ, 3 -> cyl, 10 -> knot, 20 -> `t_hmap_frenet()` (`:85`), 21 -> `t_hmap_axisNB()` (`:87`), default abort. The `t_hmap_*()` generic constructor with no arguments is `hmap_*_init` (reads the parameter file, see 3). After construction `sf%which_hmap=which_hmap` (`:94`). With `hmap_in` present: abort if `which_hmap /= hmap_in%which_hmap` (`:96`), otherwise `ALLOCATE(sf,source=hmap_in)` (deep copy, `:98`). Under `PP_WHICH_HMAP` (see 7) only `CASE(PP_WHICH_HMAP)` is compiled (`:71`).
* `hmap_new_auxvar(hmap, zeta(:), xv(:), do_2nd_der)` (`:107-207`). Allocates `xv(1:nzeta)` of the concrete auxvar type and fills it in `!$OMP PARALLEL DO SCHEDULE(STATIC)` over `i=1,nzeta` (`:136-141` fixed-hmap branch, `:145-203` dynamic branch with `SELECT TYPE`), `xv(i) = t_hmap_<id>_auxvar(hmap, zeta(i), do_2nd_der)`.

### 1.4 Who calls what

All production calls go through the module variable `hmap` (`functionals/mhd3d/mhd3d_vars.F90:44-49`, `TYPE(PP_T_HMAP),ALLOCATABLE :: hmap` and `hmap_auxvar(:)`).

**`functionals/mhd3d/mhd3d.F90` (init and teardown)**
* `:138-139` `which_hmap=GETINT("which_hmap",Proposal=1)`, `CALL hmap_new(hmap,which_hmap)` (which_init=0 branch). `:140-144`: if `hmap%nfp/=-1` then `nfp_loc=hmap%nfp` else `nfp_loc=GETINT("nfp")`. So for ids 20/21 the file/ini `hmap_nfp` / `NFP` overrides `nfp`.
* `:186-187` which_init=1 (VMEC branch): forced `which_hmap=1`. So ids 20/21 only exist with `which_init=0`.
* `:239`, `:249`: `mn_nyq(2)=1+fac_nyq*(MAXVAL((/X1_mn_max(2),X2_mn_max(2),LA_mn_max(2)/))+hmap%n_max)` (`mn_nyq_min` at 239). `hmap%n_max` therefore sets the number of zeta integration points: for id 21 `n_max=(nzeta-1)/2` from the file (`hmap_axisNB.F90:183`); for id 20 it is the input `hmap_n_max`.
* `:275` `CALL hmap_new_auxvar(hmap,X1_base%f%zeta_IP,hmap_auxvar,.FALSE.)`. This is THE auxvar array used by `eval_all`. Size = `mn_nyq(2)` (zeta integration points of one field period), `do_2nd_der=.FALSE.`.
* `:1193` `hmap_new_auxvar(hmap,X1_base%f%x_IP(2,:),hmap_xv,.FALSE.)` (size `mn_IP`) then `:1196` `lambda_Solve(..., hmap, hmap_xv, ...)`, `:1199` deallocate. (Initial lambda.)
* `:1533-1534` `SDEALLOCATE(hmap)`, `SDEALLOCATE(hmap_auxvar)`.

**`functionals/mhd3d/mhd3d_evalfunc.F90`**
* `:302-307` in `EvalAux` (starts `:240`): the only call of `eval_all`:
  `CALL hmap%eval_all((/X1_base%f%mn_nyq(1),X1_base%f%mn_nyq(2),nGP_end-nGP_str+1/),2,hmap_auxvar, X1_IP_GP,X2_IP_GP,dX1_dthet,dX2_dthet,dX1_dzeta,dX2_dzeta, J_h,g_tt,g_tz,g_zz, Jh_dq1,gtt_dq1,gtz_dq1,gzz_dq1, Jh_dq2,gtt_dq2,gtz_dq2,gzz_dq2, g_t1,g_t2,g_z1,g_z2,Gh11,Gh22)`.
  `dim_zeta=2`. The actual arguments are 2D `(mn_IP, nGP)` module arrays passed to explicit-shape 3D dummies (Fortran sequence association): the dummy index is `i=theta` (fastest), `j=zeta`, `k=radial Gauss point`, flat index `i + (j-1)*mn_nyq(1)` equals the `mn_IP` index of `fbase%x_IP` (theta fastest, `fbase.F90`: `DO nIP; DO mIP` loop building `x_IP`). Output arrays `J_h, g_tt, ...` are `(mn_IP, nGP_str:nGP_end)` (allocated `:142-150`).
  Used downstream: `J_h` -> `detJ=J_p*J_h` (`:318-326`, with MIN/MAX reductions and the Jacobian check), `sJ_h=1/J_h` (`:406`), volume (`:457`); `g_tt,g_tz,g_zz` -> field `b`-terms (`:399-407`); `Jh_dq*, g_t*, g_z*, gtt_dq*, gtz_dq*, gzz_dq*` -> force coefficients `coefY*` (`:637-748`); `Gh11, Gh22` -> preconditioner.
* `:1155-1156` in `BuildPrecond` (free boundary only): `hmap%eval_Jh_dq(qloc,(/1,0,0/))`, `(/0,1,0/)` inside an `!$OMP ... REDUCTION(+:DX1_nn,DX2_nn)` loop.
* `:1623` free-boundary force: `J_h_boundary(i_mn)=hmap%eval_Jh(qloc)`.

**`functionals/mhd3d/lambda_solve.F90`** (`hmap_in`, `hmap_xv(mn_IP)`): `:118` `eval_Jh_aux`, `:144-155` three `eval_gij_aux` (g_tt, g_tz, g_zz with qL/qR = (dX1dthet,dX2dthet,0) and (dX1dzeta,dX2dzeta,1)), each divided by `detJ`.

**`functionals/mhd3d/mhd3d_visu.F90`**: `:94,:804` `hmap%which_hmap.NE.3`; `:116,:1437,:1450` `eval`; `:363/:365` `hmap_new_auxvar(...,.TRUE./.FALSE.)`; `:487-491` `eval_aux`, `eval_dxdq_aux`; `:505-507`, `:589-650` `eval_gij_aux`, `eval_gij_dq_aux`; `:571-574` `eval_Jh_aux`, `eval_Jh_dq_aux`; `:700-754` `eval_dxdq`; `:1152` auxvar, `:1250-1253` `eval_aux`, `eval_dxdq_aux`.

**`pygvec/state.F90`** (Python entry points; module var `hmap` from `MHD3D_vars`): `:900-901` `eval`, `get_dx_dqi`; `:930-934` aux (`.FALSE.`) `eval_aux`, `get_dx_dqi_aux`; `:959-960`, `:984-988` same for lists; `:1023-1101` `hmap_new_auxvar(...,.TRUE.)`, `eval_gij_aux` and `eval_gij_dq_aux` (metric derivatives, needs 2nd-der auxvar); `:1137-1140` `get_ddx_dqij_aux` (`.TRUE.`); `:1161-1163` `eval_Jh_dq`; `:1188-1193` `eval_Jh_dq_aux` (`.TRUE.`); `:1307` passes `hmap` to `t_sfl_boozer`.

**Others (out of project scope per PORT_PLAN)**: `transform_sfl/sfl_boozer.F90:121` (auxvar `.TRUE.`), `:291-303` (`eval_Jh_aux`, `eval_gij_aux`); `transform_sfl/transform_sfl.F90:126`; `readstate/readstate.F90:160-166` (`hmap_new(hmap_r,which_hmap_r)` re-reads hmap parameters from the parameter file; aborts if `hmap_r%nfp /= nfp_r` of the state file), `restart/restart.F90:125` (writes `which_hmap` to the state file) and `:198`; `gvec_to_gene`, `gvec_to_castor3d` use `eval`, `eval_dxdq`, `eval_Jh`, `eval_gij`.

Call-count note: only `eval_all` is hot (via `eval_all_e`). All other calls are initialisation, post-processing or free boundary.

---

## 2. Data structures

### 2.1 Id 21: `t_hmap_axisNB` (`hmap_axisNB.F90:43-96`) extends `c_hmap`

| Field | Type / shape | Meaning |
|---|---|---|
| `initialized` | LOGICAL | set `.TRUE.` at end of `init_params` (`:246`) |
| `nfp` (inherited) | INTEGER | from file scalar `NFP`, overwritten at read (`:431`) |
| `n_max` (inherited) | INTEGER | `(nzeta-1)/2` (`:183`), integer division |
| `nzeta` | INTEGER | points per field period, from file scalar `axis/nzeta` (`:433`) |
| `sgn_rot` | INTEGER (+1/-1) | direction in which xyz rotates about Z from one field period to the next (`:168-176`) |
| `zeta(1:nzeta)` | REAL(wp) | zeta of the samples in ONE field period, read from file. Only `zeta(1)` enters the Fourier fit (the rest is assumed equidistant); all are used in `CheckFieldPeriodicity`, `cosz/sinz`, and tests |
| `xyz(3,1:nfp*nzeta)` | REAL(wp) | axis X0 on a full turn, component index first |
| `Nxyz(3,1:nfp*nzeta)`, `Bxyz(3,1:nfp*nzeta)` | REAL(wp) | N and B vectors on a full turn. Not unit, not orthogonal to each other or to the tangent |
| `xyz_hat_modes(3,modes)`, `Nxyz_hat_modes(3,modes)`, `Bxyz_hat_modes(3,modes)` | REAL(wp) | 1D Fourier coefficients (one field period) of the "hat" (corotating) components, `modes = 2*n_max+1` |
| `ncfile` | CHARACTER(1024) | file name |
| `fb_hat` | `t_fbase` | 1D Fourier base, built as `t_fBase((/0,n_max/),(/1,nzeta/),nfp,"_sincos_",.FALSE.)` (`:196`) |
| `nc` | `CLASS(t_ncfile)` | netCDF handle. Only used during init and freed in the finalizer |

`fb_hat` layout (`fbase.F90:131-300`, with `m_max=0`, `n_nyq=nzeta`): `modes_sin=n_max` and `modes_cos=n_max+1`, `modes=2*n_max+1`. Mode order is sine first: `iMode=1..n_max` are sin modes with `Xmn=(m=0, n*nfp)`, `n=1..n_max`; then `iMode=n_max+1..2*n_max+1` are cos modes with `n=0..n_max` (`fbase.F90`, "SINE"/"COSINE" blocks). Basis functions are `sin(m*theta - nn*zeta)` and `cos(m*theta - nn*zeta)` with `nn=n*nfp`, and here `m=0`, so **the sine mode is `-sin(nn*zeta)`** and the cos mode is `cos(nn*zeta)`. `fbase_init` aborts if `nzeta < 2*n_max+1` (`fbase.F90:~160`), which `n_max=(nzeta-1)/2` always satisfies; for even `nzeta` the Nyquist mode is dropped.

`t_hmap_axisNB_auxvar` (`:37-41`) extends `c_hmap_auxvar` (so also `zeta`, `do_2nd_der`): `X0,T,N,B,Np,Bp,Tp,Npp,Bpp` (each REAL(3)), `NxB,NpxB,NxBp` (each REAL(3)), scalars `BB,NN,NB,BpN,BpB,NpN,NpB`. In total `1 + 27 + 9 + 7 = 44` doubles plus a LOGICAL. `Tp,Npp,Bpp` are left undefined when `do_2nd_der=.FALSE.` (the function result is not initialised, `:332-366`). In C, zero-initialise them.

### 2.2 Id 20: `t_hmap_frenet` (`hmap_frenet.F90:61-96`) extends `c_hmap`

| Field | Type / shape | Meaning |
|---|---|---|
| `initialized` | LOGICAL | |
| `nfp`, `n_max` (inherited) | INTEGER | `nfp=hmap_nfp` (must be >0, `:158-161`), `n_max=hmap_n_max` (`:163`) |
| `rc(0:n_max)`, `rs(0:n_max)` | REAL(wp) | cos / sin coefficients of R0(zeta) |
| `zc(0:n_max)`, `zs(0:n_max)` | REAL(wp) | cos / sin coefficients of Z0(zeta) |
| `Xn(0:n_max)` | INTEGER | mode numbers `n*nfp` (`:164-167`) |
| `omnig` | LOGICAL | `.TRUE.`: sigma switches sign at pi/nfp |

Curve: `R0(zeta)=sum_n rc(n)cos(n nfp zeta)+rs(n)sin(n nfp zeta)`, same for Z0 (`eval_fourier1d`, `:1233-1268`; note the in-code comment on `Rc` in `init_params` says `cos(-n*zeta)` but the code uses `+n*nfp*zeta`), `X0=(R0 cos zeta, R0 sin zeta, Z0)`. Requires `rc(0)>0` (`:169-172`).

`t_hmap_frenet_auxvar` (`:44-47`): `zeta, do_2nd_der` (inherited), `lp,kappa,tau,sigma,lp_p,kappa_p,tau_p` (REAL), `X0,T,N,B` (REAL(3)). `lp_p,kappa_p,tau_p` undefined if `do_2nd_der=.FALSE.`.

---

## 3. Parameters and netCDF file contents

### 3.1 Parameters read

`hmap_new` -> `t_hmap_axisNB()` -> `hmap_axisNB_init` (`hmap_axisNB.F90:117-133`):

| Name | Type | Default | Use |
|---|---|---|---|
| `which_hmap` | int | 1 (`mhd3d.F90:138`) | 21 or 20 |
| `hmap_ncfile` | string | none (`GETSTR` without default, `:130`), required | path to the G-frame netCDF file, relative to the working directory |
| `hmap_nvisu` | int | -1 (`:131`) | if >0, write `visu_hmap_axisNB.*` with `nvisu*nfp+1` points (`Visu_axisNB`, `:554`). Not needed for the port |

`hmap_new` -> `t_hmap_frenet()` -> `hmap_frenet_init` (`hmap_frenet.F90:110-141`):

| Name | Type | Default |
|---|---|---|
| `hmap_nfp` | int | none, required (`:127`); must be >0 |
| `hmap_n_max` | int | none, required (`:128`) |
| `hmap_nvisu` | int | -1 (`:129`) |
| `hmap_rc`, `hmap_rs`, `hmap_zc`, `hmap_zs` | real arrays, `n_max+1` entries each | 0 for all entries (`:131-134`) |
| `hmap_omnig` | logical | `.FALSE.` (`:136`) |

Params are read by the generic ReadInTools (`GETSTR/GETINT/GETREALARRAY/GETLOGICAL`); they are read **again** at every `hmap_new` call, also in `readstate` (restart/post-processing), so the parameter file must be available there.

### 3.2 netCDF file (id 21), "G-frame file"

Written by `python/gvec/gframe.py:469-545` (`write_Gframe_ncfile`, file version 301 = "3.0.1"), read by `ReadNETCDF` (`hmap_axisNB.F90:417-445`). NetCDF-4 (groups) is required.

Dimensions in file: `vec=3`, `nzeta_axis=nzeta`, `nzetaFull_axis=nzeta*nfp` (`gframe.py:513-518`).

| Variable (exact name, incl. brackets) | netCDF type | File shape (C order) | Read by Fortran? | Meaning |
|---|---|---|---|---|
| `VERSION` | int64 | scalar | no | 301 |
| `NFP` | int64 | scalar | yes, `get_scalar("NFP")` (`:431`) | field periods -> `sf%nfp` |
| `axis/n_max` | int64 | scalar | no | `(nzeta-1)/2` (Fortran recomputes it) |
| `axis/nzeta` | int64 | scalar | yes (`:433`) | points per field period -> `sf%nzeta` |
| `axis/zeta(:)` | double | `(nzeta_axis)` | yes (`:436`) | zeta of the first field period, `zeta[i]=zeta[0]+i*(2pi/nfp)/nzeta`, `zeta[0]` arbitrary (file header comment: `(i+0.5)/nzeta*(2pi/NFP)`) |
| `axis/xyz(::)` | double | `(vec=3, nzetaFull_axis)` | yes (`:438`) | axis points on a full turn, endpoint excluded; `xyz[:,j+fp*nzeta]=axis(zeta[j]+fp*2pi/NFP)` |
| `axis/Nxyz(::)` | double | `(3, nzetaFull_axis)` | yes (`:440`) | normal vector N |
| `axis/Bxyz(::)` | double | `(3, nzetaFull_axis)` | yes (`:442`) | binormal vector B |
| `boundary/...` | | | no (read elsewhere: boundary init, not hmap) | `boundary/{ntheta,nzeta,m_max,n_max,lasym}`, `theta`, `zeta`, `X(::)`, `Y(::)` |

Names such as `"axis/xyz(::)"` are literal variable names in group `axis`; `ncfile_enter_groups` splits at `/` and walks `nf90_INQ_NCID` (`io_netcdf.F90:164-198`). The C port must call `nc_inq_ncid(ncid,"axis",&grp)` then `nc_inq_varid(grp,"xyz(::)",&id)`.

Array orientation. `ncfile_get_array` with default `transpose=.TRUE.` (`io_netcdf.F90:354-466`) turns the file array of C-shape `(3,N)` into a Fortran array `xyz(3,N)`, i.e. `xyz(c,i) = file[c][i]` (memory order of the Fortran array: component fastest, interleaved xyz per point; the file is component-major). In C either keep `file[c*N+i]` or transpose on read, but the dump comparison (section 9) must use the same convention.

Integer scalars are int64 in the file and read into default INTEGER by `nf90_get_var` (netCDF converts).

Representation. The file holds samples in real space, not Fourier or spline data. The Fortran code Fourier-transforms them at init (4.1), and every evaluation at arbitrary zeta (including the zeta integration points) uses the truncated Fourier series, i.e. **trigonometric interpolation along zeta**, per field period, in rotating "hat" components. There is no B-spline in hmap. (B-splines are in the radial `sbase`, not here.)

---

## 4. Algorithms

Notation: `T=dX0/dzeta` (NOT normalised, not unit), `N, B` frame vectors from the file, `' = d/dzeta`. In-plane position `q=(q1,q2)`.

### 4.1 Id 21 map and init pipeline

Map (`hmap_axisNB.F90:763-788`, comment `:777-782`):

    x(q1,q2,zeta) = X0(zeta) + q1*N(zeta) + q2*B(zeta)
    F:  x_out = X0 + (q1*N + q2*B)

Tangent vectors: `dx/dq1=N`, `dx/dq2=B`, `dx/dq3 = T + q1*N' + q2*B'` (`:871-893`, aux version `:898-915`). `eval_dxdq` (`:817-846`): `N*q_vec(1)+B*q_vec(2)+(T+q1*Np+q2*Bp)*q_vec(3)`, evaluated in this operator order. Second derivatives (`:920-945`): `d11=0, d12=0, d13=N', d22=0, d23=B', d33=T'+q1*N''+q2*B''` (`Tp,Npp,Bpp` from `eval_TNB`).

`hmap_axisNB_init_params(ncfile,nvisu)` (`:139-251`), order of operations (MPIroot only for steps 2-5, then broadcasts; MPI is off in the port):
1. `ncfile_init(sf%nc,sf%ncfile,"r")`; `ReadNETCDF` (`:165-166`): fills `nfp, nzeta, zeta, xyz, Nxyz, Bxyz` (3.2); closes file (`:444`).
2. `sgn_rot` (`:168-180`): default 1. If `nfp>2`: let `d1 = SUM((xyz(:,1+nzeta) - rodrigues(xyz(:,1),+2pi/nfp))**2)`; if `d1<1e-12` then `sgn_rot=1`; else if `SUM((xyz(:,1+nzeta) - rodrigues(xyz(:,1),-2pi/nfp))**2) < 1e-12` then `-1`; else abort "problem with check of field period rotation". `rodrigues(pos,angle)` (`:531-546`): `vec*COS(a)+CROSS(axis,vec)*SIN(a)+axis*SUM(axis*vec)*(1-COS(a))` with `axis=(0,0,1)`, origin 0. For `nfp<=2` no check, `sgn_rot=1`.
3. `n_max=(nzeta-1)/2` (`:183`).
4. `fb_hat = t_fBase((/0,n_max/),(/1,nzeta/),nfp,"_sincos_",.FALSE.)` (`:196`), `modes=2*n_max+1`.
5. Build `cosz(1:nzeta*nfp)`, `sinz(...)` (`:201-206`): for `i=1..nfp`, indices `nzeta*(i-1)+1 : nzeta*i`: `cosz = COS(zeta(1:nzeta) + TWOPI*(REAL(i-1)/REAL(nfp)))`, `sinz` likewise. Then `X_hat_modes = transform_to_hat(X, msg)` for `X` in `xyz, Nxyz, Bxyz` (`:207-209`).
6. `transform_to_hat` (`:263-298`): per point `p=1..nzeta*nfp`:
   `to_hat(1,p)=xyz(1,p)*cosz(p)+sgn_rot*xyz(2,p)*sinz(p)`;
   `to_hat(2,p)=xyz(2,p)*cosz(p)-sgn_rot*xyz(1,p)*sinz(p)`; `to_hat(3,p)=xyz(3,p)`.
   Evaluation order is Fortran left to right: `(a*c) + ((sgn*b)*s)`; `sgn` is converted to double (exact).
   Periodicity check (`:276-293`): for `i=2..nfp` and each component, `MAXVAL(ABS(to_hat(c,1:nzeta) - to_hat(c,nzeta*(i-1)+1:nzeta*i))) > 1e-12` aborts ("non-field periodic data").
   Fourier fit, per component `c=1..3` (`:295-297`): `to_hat_modes(c,:) = fb_hat%initDOF(to_hat(c,1:nzeta), thet_zeta_start=(/0.,zeta(1)/))`. Only the first field period is used.
7. `fBase_initDOF` with `thet_zeta_start` (`fbase.F90:1243-1263`): `x_IP_shift(1,:)=x_IP(1,:)-x_IP(1,1)+0.` (equals 0 exactly: `m_nyq=1`, `thet_IP(1)=(1-0.5)*TWOPI`); `x_IP_shift(2,:)=x_IP(2,:)-x_IP(2,1)+zeta(1)`, where `x_IP(2,i)=zeta_IP(i)=(REAL(i)-0.5)*d_zeta0`, `d_zeta0=TWOPI/REAL(nzeta*nfp)` (value of `d_zeta` before `fbase.F90`'s final `d_zeta=d_zeta*REAL(nfp)`). So the sample positions used in the fit are `zeta(1)+(i-1)*d_zeta0` computed this way (up to rounding), **not** the `zeta(i)` read from the file. Then `projectxntoDOF(add=.FALSE., factor=d_thet*d_zeta, deriv=0, np=nzeta, xn=x_IP_shift, yn=g, DOFs)` (`fbase.F90:1068-1087`): `base_xn = eval_xn(0,np,xn)` of shape `(nzeta, modes)`, then BLAS `DGEMV('T', nzeta, modes, alpha=factor, base_xn, nzeta, yn,1, beta=0, DOFs,1)` (macro `__PAMATVEC_T(radd,DOFs,factor,base_xn,yn)`), i.e. `DOFs(j)=factor*sum_i base_xn(i,j)*g(i)`. Then `DOFs(j)=snorm_base(j)*DOFs(j)`. Constants: `d_thet=TWOPI/REAL(1)=TWOPI`, `d_zeta=(TWOPI/REAL(nzeta*nfp))*REAL(nfp)`, `factor=d_thet*d_zeta`; `snorm_base=1/(TWOPI*TWOPI)` for the (m=0,n=0) mode, `2/(TWOPI*TWOPI)` otherwise (`fbase.F90:~265-272`). Mathematically `DOF_n = (2/nzeta) sum_i g_i f_n(zeta_i)` with `f_n=cos(nn zeta)` or `-sin(nn zeta)`, and `1/nzeta` for n=0.
   `eval_xn` arguments (deriv=0): sin modes `SIN(REAL(Xmn(1))*xn(1,:)-REAL(Xmn(2))*xn(2,:))` with `xn(1,:)=0`, cos modes `COS(...)` (`fbase.F90:674-745`).
8. `CheckFieldPeriodicity(sf,sgn_rot,error_nfp)` (`:214`, routine `:470-525`): for `ifp=0..nfp` (inclusive!) and `iz=1..nzeta` evaluates `eval_TNB` at `zeta(iz)+ifp*dzeta_fp` and `zeta(iz)+(ifp+1)*dzeta_fp` (`dzeta_fp=TWOPI/REAL(nfp)`), and requires `SUM((X0_b - rodrigues(X0_a, sgn_rot*dzeta_fp))**2)<1e-12`, likewise for `X0+N` and `X0+B`. Failure counters set `error_nfp=-10/-20/-30`; the caller aborts if `error_nfp<0` (`:215-218`). Pure diagnostic; no state change.
9. Handedness check (`:224-246`): for `i=1..97`, `zeta=TWOPI*REAL(i-1)/(nfp*97.0_wp)`: `eval_TNB` -> `Jh=SUM(T*CROSS(N,B))`; track min/max. If `min_Jh<0` abort (message distinguishes "negative everywhere" if `max_Jh<0`, else "positive and negative"). `Jh=0` passes.
10. `initialized=.TRUE.` (`:246`). `IF(.NOT.test_called) CALL hmap_axisNB_test(sf)` (`:249`): `testlevel` default is -1 (`globals/globals.F90:40`), so it returns immediately.

### 4.2 `eval_TNB` (`hmap_axisNB.F90:1254-1343`): curve and frame from Fourier modes at one zeta

Inputs `zeta`; outputs `X0,T,N,B,Np,Bp` and optional `Tp,Npp,Bpp`. Steps, all in this order:
1. `base_x = fb_hat%eval(0,(/0.,zeta/))`, `base_dxdz = fb_hat%eval(DERIV_ZETA,(/0.,zeta/))`, size `modes` (`:1280-1281`). Per mode (`fbase.F90:674-745`): argument `arg = REAL(Xmn(1))*0 - REAL(Xmn(2))*zeta`, `nn=Xmn(2)=n*nfp`.
   * sin modes (iMode 1..n_max): `base=SIN(arg)`, `d/dzeta: -nn*COS(arg)`, `d2: -(nn**2)*SIN(arg)`.
   * cos modes (n_max+1..2*n_max+1): `base=COS(arg)`, `d/dzeta: +nn*SIN(arg)`, `d2: -(nn**2)*COS(arg)`.
   (`REAL(Xmn(2)**2)` is an INTEGER square converted to double.) `base_ddxdzz` (deriv `DERIV_ZETA_ZETA=33`) only if any of Tp, Npp, Bpp is requested (`:1291-1296`).
2. Hat components, one `DGEMV('N', 3, modes, 1.0, Mat(3,modes), 3, vec, 1, 0.0, y, 1)` each (`__MATVEC_N`, `defines.FPP:145,159`): `X0_hat = xyz_hat_modes*base_x`, `N_hat = Nxyz_hat_modes*base_x`, `B_hat = Bxyz_hat_modes*base_x`, `T_hat = xyz_hat_modes*base_dxdz`, `Np_hat`, `Bp_hat` likewise, and (optional) `Tp_hat=xyz_hat_modes*base_ddxdzz`, `Npp_hat`, `Bpp_hat` (`:1285-1295`). Reference BLAS semantics: `y=0`, then `for j=1..modes: y(1:3) += x(j)*A(1:3,j)` (column order, i.e. sin modes first). Optimised BLAS (OpenBLAS/MKL) uses a different internal accumulation and FMA, so the result may differ in the last bits. See open question Q1.
3. Rotate back (`:1300-1340`), `c=COS(zeta)`, `s=SIN(zeta)`, `g=sgn_rot` as real:

        X0 = ( X0_hat(1)*c - g*X0_hat(2)*s ,  X0_hat(2)*c + g*X0_hat(1)*s ,  X0_hat(3) )
        T  = ( (T_hat(1)-g*X0_hat(2))*c - (g*T_hat(2)+X0_hat(1))*s ,
               (T_hat(2)+g*X0_hat(1))*c + (g*T_hat(1)-X0_hat(2))*s ,  T_hat(3) )
        N  = ( N_hat(1)*c - g*N_hat(2)*s ,  N_hat(2)*c + g*N_hat(1)*s ,  N_hat(3) )
        Np = ( (Np_hat(1)-g*N_hat(2))*c - (g*Np_hat(2)+N_hat(1))*s ,
               (Np_hat(2)+g*N_hat(1))*c + (g*Np_hat(1)-N_hat(2))*s ,  Np_hat(3) )
        B, Bp: same as N, Np with B_hat, Bp_hat
        Tp = ( (Tp_hat(1)-2*g*T_hat(2)-X0_hat(1))*c - (g*(Tp_hat(2)-X0_hat(2))+2*T_hat(1))*s ,
               (Tp_hat(2)+2*g*T_hat(1)-X0_hat(2))*c + (g*(Tp_hat(1)-X0_hat(1))-2*T_hat(2))*s ,  Tp_hat(3) )
        Npp, Bpp: same as Tp with (Npp_hat,Np_hat,N_hat) resp. (Bpp_hat,Bp_hat,B_hat)

   The tangent `T` is the derivative of the rotated vector; this is the only place the `zeta`-dependence of the rotation is included. `2*g*T_hat(2)` is `(2*g)*T_hat(2)` (integer product first, exact). Expression order is exactly as written (left to right inside each parenthesis).

This evaluates the curve with the trigonometric polynomial in `zeta` and ignores the actual file `zeta` array (apart from `zeta(1)` in the fit).

### 4.3 `hmap_axisNB_init_aux` (`:332-366`): precomputation per zeta point

For each `zeta` (called from `hmap_new_auxvar`, OMP over zeta points):
* `do_2nd_der=.TRUE.`: `eval_TNB(zeta, X0,T,N,B,Np,Bp, Tp=,Npp=,Bpp=)` else without the optional ones (`:346-355`).
* `NxB=CROSS(N,B)`, `NpxB=CROSS(Np,B)`, `NxBp=CROSS(N,Bp)` (`:356-358`), `CROSS(a,b)=(a2*b3-a3*b2, a3*b1-a1*b3, a1*b2-a2*b1)` (`globals/globals.F90:448-458`).
* Dot products (`SUM(a*b)`, sequential `(a1b1+a2b2)+a3b3`): `NN=N.N, BB=B.B, NB=N.B, NpN=Np.N, NpB=Np.B, BpN=Bp.N, BpB=Bp.B` (`:359-365`).

### 4.4 `hmap_axisNB_eval_all_e` (`:692-758`): the hot pointwise routine

PURE SUBROUTINE. Inputs (6 scalars): `q1, q2, dX1_dt, dX2_dt, dX1_dz, dX2_dz`, plus `xv` (fields used: `T,N,B,Np,Bp,NxB,NN,BB,NB,NpN,NpB,BpN,BpB`; `X0,Tp,Npp,Bpp,NpxB,NxBp` are not used). Outputs 18 scalars. `Gh21,Gh31,Gh32,Gh33` and `Tq(3)` are local. With `G_ij = (dx/dq^i).(dx/dq^j)`, `i,j=1..3` (q3=zeta), `Tq = dx/dq3 = T+q1 N'+q2 B'`:

    Tq    = (T + q1*Np + q2*Bp)                       ! vector, (T+q1*Np)+q2*Bp
    Gh11  = NN ;  Gh21 = NB ;  Gh22 = BB             ! Gh11, Gh22 are outputs
    Gh31  = SUM(N*Tq)  ;  Gh32 = SUM(B*Tq)  ;  Gh33 = SUM(Tq*Tq)
    Jh    = SUM(Tq*NxB)         ! = Tq.(N x B), signed; NOT sqrt(det G)
    Jh_dq1 = SUM(Np*NxB) ; Jh_dq2 = SUM(Bp*NxB)       ! zeta-derivative not included here

    g_t1 = Gh11*dX1_dt + Gh21*dX2_dt                   ! sum_i dq^i/dtheta G_i1,  (dq/dtheta=(dX1_dt,dX2_dt,0))
    g_t2 = Gh21*dX1_dt + Gh22*dX2_dt
    g_z1 = Gh11*dX1_dz + Gh21*dX2_dz + Gh31            ! dq/dzeta=(dX1_dz,dX2_dz,1)
    g_z2 = Gh21*dX1_dz + Gh22*dX2_dz + Gh32

    g_tt = dX1_dt*g_t1 + dX2_dt*g_t2
    g_tz = dX1_dt*g_z1 + dX2_dt*g_z2
    g_zz = dX1_dz*(g_z1+Gh31) + dX2_dz*(g_z2+Gh32) + Gh33

    g_tt_dq1 = 0 ; g_tt_dq2 = 0
    g_tz_dq1 = NpN*dX1_dt + NpB*dX2_dt
    g_tz_dq2 = BpN*dX1_dt + BpB*dX2_dt
    g_zz_dq1 = 2*( SUM(Np*Tq) + NpN*dX1_dz + NpB*dX2_dz )
    g_zz_dq2 = 2*( SUM(Bp*Tq) + BpN*dX1_dz + BpB*dX2_dz )

(Fortran `:719-756`; the derivative block uses `dG13/dq1=N'.N`, `dG23/dq1=N'.B`, `dG33/dq1=2N'.Tq`, same for `dq2` with `B'`.) All `SUM` over 3 components in order 1,2,3. `SUM(Tq*NxB)` as `(Tq1*NxB1 + Tq2*NxB2) + Tq3*NxB3`.

All 18 outputs are defined for every point. No aborts or checks inside. No sqrt anywhere. Operation count per point: about 16 mult/add for Tq + 3 dots (3*5) + Jh (5) + 2 dots (10) + about 40 for the rest ≈ 100 flops. `g_tt_dq*` are literal zeros.

Check `eval_all_e` against pointwise routines (this is what `hmap_axisNB_test` testlevel>=2 does at `:1668-1797`): `Jh` equals `eval_Jh`, `g_tt=eval_gij(q_thet,q,q_thet)` with `q_thet=(dX1_dt,dX2_dt,0)`, `g_tz` with `q_zeta=(dX1_dz,dX2_dz,1)`, `g_t1=eval_gij(q_thet,q,(1,0,0))`, `g_z1=eval_gij(q_zeta,q,(1,0,0))`, `Gh11=eval_gij((1,0,0),q,(1,0,0))`, etc. The evaluation order inside `eval_gij` differs from `eval_all_e`, so equality only holds to rounding (test tolerance 1e-11).

### 4.5 `hmap_axisNB_eval_all` (`:623-686`)

`SELECT TYPE(xv)` -> `TYPE IS(t_hmap_axisNB_auxvar)`; `SELECT CASE(dim_zeta)`; for each case a `!$OMP PARALLEL DO COLLAPSE(3) SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(i,j,k)` over `DO k=1,ndims(3); DO j=1,ndims(2); DO i=1,ndims(1)` calling `eval_all_e(xv(i or j or k), q1(i,j,k), ...)`: `dim_zeta=1 -> xv(i)` (`:652-661`), `2 -> xv(j)` (`:663-672`), `3 -> xv(k)` (`:674-683`). Every point is independent, so results do not depend on thread count or loop order.

### 4.6 Pointwise / aux routines (id 21), formulas

Notation `Tq=T+q1*Np+q2*Bp`.
* `eval_Jh(q)` (`:973-996`): `Jh=SUM((T+q1*Np+q2*Bp)*CROSS(N,B))`; **abort if `Jh<1.0e-8`** (message "Jh<0", `RealInfo=zeta*nfp/TWOPI`) (`:990`). `eval_Jh_aux` (`:1001-1017`): `SUM((xv%T+q1*xv%Np+q2*xv%Bp)*xv%NxB)`, no check.
* `eval_Jh_dq(q,qv)` (`:1022-1046`), with `Tp,Npp,Bpp`:
  `SUM(( qv1*Np + qv2*Bp + qv3*(Tp+Npp*q1+Bpp*q2) )*CROSS(N,B) + qv3*( (T+Np*q1)*CROSS(N,Bp) + (T+Bp*q2)*CROSS(Np,B) ))`.
  Aux version (`:1051-1073`) uses `NxB, NxBp, NpxB` from `xv` (needs `do_2nd_der=.TRUE.`, not checked). This is d/dq of `Tq.(N x B)` with the three terms `Tq'.(NxB) + Tq.(N'xB)...`: the written form uses `(T+q1*Np)` with `N x B'` and `(T+q2*Bp)` with `N' x B` (the product rule on `N x B`).
* `eval_gij(qL,q_G,qR)` (`:1079-1110`): `g_ab = SUM(N*N)*qL1*qR1 + SUM(B*B)*qL2*qR2 + SUM(Tq*Tq)*qL3*qR3 + SUM(N*B)*(qL1*qR2+qL2*qR1) + SUM(N*Tq)*(qL1*qR3+qL3*qR1) + SUM(B*Tq)*(qL2*qR3+qL3*qR2)`, left to right. The `_aux` version (`:1115-1141`) takes `NN, BB, NB` from `xv`.
* `eval_gij_dq(qL,q_G,qR,qv)` (`:1150-1198`, aux `:1205-1243`): with `NpN,NpB,BpN,BpB`, `TqNp=SUM(Tq*Np)`, `TqBp=SUM(Tq*Bp)`, `Tq_p=Tp+q1*Npp+q2*Bpp`:

        g_ab_dq = 2*( qv3*( NpN*(qL1*qR1) + BpB*(qL2*qR2) )
                      + ( qv1*TqNp + qv2*TqBp + qv3*SUM(Tq*Tq_p) )*(qL3*qR3) )
                + qv3*( BpN + NpB )*(qL1*qR2+qL2*qR1)
                + ( qv1*NpN + qv2*BpN + qv3*( TqNp + SUM(N*Tq_p) ) )*(qL1*qR3+qL3*qR1)
                + ( qv1*NpB + qv2*BpB + qv3*( TqBp + SUM(B*Tq_p) ) )*(qL2*qR3+qL3*qR2)
* `eval` (`:763-788`), `eval_aux` (`:794-812`): `X0+(q1*N+q2*B)`. In `eval`, `N,B` come from `eval_TNB` (so a full DGEMV chain per call).

### 4.7 Id 20 (`hmap_frenet`): frame, derivatives, aux, `eval_all_e`

Map: `x = X0(zeta) + sigma*(q1*N + q2*B)` with the orthonormal signed Frenet frame (`:589-635`; aux `:638-655`). Frame from the curve derivatives (`hmap_frenet_eval_X0_fromRZ`, `:1172-1228`, `PURE`):
* `eval_fourier1d(n_max,xn,xc,xs,zeta,x,xp,xpp,xppp,xp4)` (`:1233-1268`): vector ops over `n=0..n_max`: `cos_nzeta=COS(REAL(xn)*zeta)`, `sin_nzeta=SIN(REAL(xn)*zeta)`, `xtmp=xc*cos+xs*sin`, `xptmp=REAL(xn)*(-xc*sin+xs*cos)`; `x=SUM(xtmp)`, `xp=SUM(xptmp)`, `xpp=SUM(REAL(-xn*xn)*xtmp)`, `xppp=SUM(REAL(-xn*xn)*xptmp)`, `xp4=SUM(REAL(xn**4)*xtmp)`. `SUM` sums in index order 0..n_max. `xn**4` and `xn*xn` are INTEGER operations (overflow for `n*nfp>215`).
* `eval_X0` (`:1172-1228`): with `R0,R0p,R0pp,R0ppp,R0p4` from `eval_fourier1d(rc,rs)` and `Z0..` from `(zc,zs)` (z goes directly to `X0(3),X0p(3),X0pp(3),X0ppp(3),Z0p4`); `c=COS(zeta), s=SIN(zeta)`:

        x    = R0*c ;               y    = R0*s
        xp   = R0p*c - R0*s ;       yp   = R0p*s + R0*c
        xpp  = R0pp*c - 2*R0p*s - R0*c ;           ypp = R0pp*s + 2*R0p*c - R0*s
        xppp = R0ppp*c - 3*R0pp*s - 3*R0p*c + R0*s ;   yppp = R0ppp*s + 3*R0pp*c - 3*R0p*s - R0*c
        X0p4 = ( R0p4*c - 4*R0ppp*s - 6*R0pp*c + 4*R0p*s + R0*c ,
                 R0p4*s + 4*R0ppp*c - 6*R0pp*s - 4*R0p*c + R0*s ,  Z0p4 )   (only if X0p4 present)
  Left-to-right evaluation, the integer factors multiply first (`2*R0p*s` = `(2*R0p)*s`). The commented alternatives in the file are NOT used.
* Frame (`init_aux` `:379-424`): `lp=SQRT(SUM(X0p*X0p))`, `T=X0p/lp`, `Bloc=CROSS(X0p,X0pp)`, `absB=SQRT(SUM(Bloc*Bloc))`, `kappa=absB/(lp**3)` (`lp**3` is `lp*lp*lp` as compiled by gfortran, order `(lp*lp)*lp`), abort if `kappa<1e-8` (`:408-410`), `sigma=sf%sigma(zeta)`, `tau=SUM(X0ppp*Bloc)/(absB**2)`, `B=Bloc/absB`, `N=CROSS(B,T)`. If `do_2nd_der`: `X0p4` also evaluated and
  `lp_p = SUM(X0pp*X0p)/lp`; `absB_p = SUM(Bloc*CROSS(X0p,X0ppp))/absB`; `kappa_p = (absB_p*lp - 3*absB*lp_p)/(lp**4)`; `tau_p = (SUM(X0p4*Bloc)*absB - 2*SUM(X0ppp*Bloc)*absB_p)/(absB**3)` (`:416-421`).
* Sigma / twist: `sigma = MERGE(SIGN(1.0_wp,SIN(nfp*zeta)), 1.0_wp, omnig)` (`:573-584`): `+1` everywhere if `omnig=.FALSE.`, else sign of `sin(nfp*zeta)` (so +1 at `sin=+0`, `zeta=0`). `d sigma/dzeta` is a Dirac delta at `kappa=0` and is ignored (comment at `:970`). There is no explicit "twist" parameter in id 20; torsion `tau` rotates `(N,B)` along the curve and enters `dx/dq3`. In id 21 the twist is contained in the input `N(zeta),B(zeta)` data (the frame need not be Frenet).
* Tangent vectors (`:740-776`): `dx/dq1=sigma*N`, `dx/dq2=sigma*B`, `dx/dq3=lp*((1-sigma*kappa*q1)*T + sigma*tau*(B*q1-N*q2))`. `eval_dxdq` (`:661-704`): `sigma*(N*qv1+B*qv2)+(Jh*T + sigma*lp*tau*(B*q1-N*q2))*qv3` with `Jh=lp*(1-sigma*kappa*q1)`; aborts if `kappa<1e-8` or `Jh<1e-12` (pointwise only). Aux version `:713-731` uses stored fields.
* Second derivatives (`:802-846`, aux `:851-871`): `d11=0, d12=0, d13=sigma*lp*(-kappa*T+tau*B), d22=0, d23=-sigma*lp*tau*N`,
  `d33 = lp_p*((1-sigma*kappa*q1)*T+sigma*tau*(B*q1-N*q2)) + lp*sigma*( -kappa_p*q1*T + tau_p*(B*q1-N*q2) + lp*( (1-sigma*kappa*q1)*(kappa*N) + sigma*tau*((-tau*N)*q1 - (-kappa*T+tau*B)*q2) ) )`.
* `eval_Jh` (`:879-912`): `lp*(1-sigma*kappa*q1)`; aborts if `kappa<1e-8` or `Jh<1e-8`. `_aux`: same, no check. `eval_Jh_dq` (`:938-974`): `-lp*sigma*kappa*qv1 + (lp_p - sigma*q1*(lp_p*kappa+lp*kappa_p))*qv3`; aux `:979-996`.
* `eval_gij` (`:1005-1048`): `Ga=-lp*tau*q2; Gb=lp*tau*q1; Gc=(lp**2)*((1-sigma*kappa*q1)**2+tau**2*(q1**2+q2**2))`; `g_ab = qL1*qR1+qL2*qR2 + Gc*qL3*qR3 + Ga*(qL1*qR3+qL3*qR1) + Gb*(qL2*qR3+qL3*qR2)`. Aux version (`:1053-1084`) uses `Gc=(lp*(1-sigma*kappa*q1))**2 + Ga*Ga + Gb*Gb` (different rounding than the pointwise one).
* `eval_gij_dq` (`:1088-1136`, aux `:1142-1165`): see source; terms `-(lp*tau*qv2+(lp_p*tau+lp*tau_p)*q2*qv3)*(qL1*qR3+qL3*qR1) + (lp*tau*qv1+(lp_p*tau+lp*tau_p)*q1*qv3)*(qL2*qR3+qL3*qR2) + 2*(qL3*qR3)*( lp**2*( qv1*((tau**2+kappa**2)*q1-sigma*kappa) + qv2*tau**2*q2 ) + qv3*( lp_p*lp*((1-sigma*kappa*q1)**2+tau**2*(q1**2+q2**2)) + lp**2*((1-sigma*kappa*q1)*(-sigma*kappa_p*q1)+tau*tau_p*(q1**2+q2**2)) ) )`.

`hmap_frenet_eval_all` (`:430-492`) has the same OMP/COLLAPSE(3) structure as axisNB (`:459-468`, `:470-479`, `:481-490`). `hmap_frenet_eval_all_e` (`:500-564`), uses `xv%lp, tau, sigma, kappa` only, `Gh21=0` omitted:

    Gh11 = 1 ; Gh22 = 1
    Gh31 = -lp*tau*q2 ; Gh32 = lp*tau*q1
    Jh_dq1 = -lp*sigma*kappa ; Jh_dq2 = 0
    Jh   = lp + Jh_dq1*q1                    ! note: not lp*(1-sigma*kappa*q1)
    Gh33 = Jh*Jh + Gh31*Gh31 + Gh32*Gh32
    g_t1 = dX1_dt ; g_t2 = dX2_dt ; g_z1 = dX1_dz + Gh31 ; g_z2 = dX2_dz + Gh32
    g_tt = dX1_dt*g_t1 + dX2_dt*g_t2
    g_tz = dX1_dt*g_z1 + dX2_dt*g_z2
    g_zz = dX1_dz*(g_z1+Gh31) + dX2_dz*(g_z2+Gh32) + Gh33
    g_tt_dq1 = g_tt_dq2 = 0
    g_tz_dq1 =  lp*tau*dX2_dt ; g_tz_dq2 = -lp*tau*dX1_dt
    g_zz_dq1 =  2*( lp*tau*(dX2_dz+Gh32) + Jh*Jh_dq1 )
    g_zz_dq2 = -2*lp*tau*(dX1_dz+Gh31)

Because `Jh` here is `lp+Jh_dq1*q1` and the aux/pointwise versions use `lp*(1-sigma*kappa*q1)`, `eval_all_e` and `eval_Jh_aux` differ by rounding for id 20.

`CheckZeroCurvature` (`:233-275`, called from init at `:194`, MPIroot): `nz=(n_max+1)*8` points `zeta=REAL(iz-1)/REAL(nz)*TWOPI/nfp`; `kappa=absB/lp**3`; zero set `kappa<1e-8`. For `omnig=.FALSE.` any zero aborts. For `omnig=.TRUE.` only exactly two zero points at `iz=1` and `iz=nz/2+1` are allowed.

### 4.8 Loop order and summation order: summary

* No loop in hmap sums over points. Each point is independent. The only sums are (a) 3-element `SUM`/dot/cross inside one point (in order 1,2,3), (b) the `n`-sum in `eval_fourier1d` (id 20, order `n=0..n_max`), (c) the `modes`-sum inside `DGEMV('N')` for the 3x`modes` products in `eval_TNB` (id 21, BLAS-dependent) and `DGEMV('T')` over the `nzeta` samples in the init fit (id 21), (d) `MAXVAL`/`SUM` in the init checks.
* Array loop order in `eval_all`: `k` outermost, `j`, `i` innermost (memory order). Threads partition the collapsed iteration space statically; this cannot change any value.

---

## 5. External calls

netCDF Fortran 90 API (only id 21, only at init, MPIroot, `io_netcdf.F90`):
* `nf90_open(name, NF90_NOWRITE, ncid)` (`:115`), `nf90_close` (`:151`).
* `nf90_inq_ncid(grp,"axis",newgrp)` (`:192`, group walking at `/`).
* `nf90_inq_varid(grp,"NFP"|"nzeta"|"zeta(:)"|"xyz(::)"|"Nxyz(::)"|"Bxyz(::)",varid)` (`:334`, `:394`).
* `nf90_get_var(grp,varid,int)` for `NFP` (root group) and `axis/nzeta` (`:337`); `nf90_inquire_variable`, `nf90_inquire_dimension` for shape discovery (`:396-400`); `nf90_get_var` into `REAL(wp)` 1D (`zeta(:)`, `:407`) and 2D (`:420`, a temporary `tmp(N,3)`, then `RESHAPE(tmp,shape(out),order=[2,1])`).
* Equivalent C API: `nc_open`, `nc_inq_ncid`, `nc_inq_varid`, `nc_get_var_int` (or `_longlong`, `NFP` and `nzeta` are int64 in the file) and `nc_get_var_double`, `nc_close`.

BLAS (the hot call sites listed here are the only ones in hmap):
* `DGEMV('N',3,modes,1.0,A,3,x,1,0.0,y,1)` x6 (or x9 with second derivatives) per `eval_TNB` call (`hmap_axisNB.F90:1285-1295`), via the macro `__MATVEC_N` -> `__GENERICMATVEC` -> `__PADGEMV` (`defines.FPP`, lines 145 and 154-159).
* `DGEMV('T',nzeta,modes,factor,base_xn,nzeta,yn,1,0.0,DOFs,1)` x3 per `initDOF` call, 3 initDOF calls at init (via `__PAMATVEC_T` in `fbase.F90:1068-1087`).
* No LAPACK. No MPI (nothing in hmap except `par_BCast`/`par_barrier` at init, which are no-ops without MPI).
* libm: `SIN, COS, SQRT, ACOS` (`PI=ACOS(-1.0_wp)`, `globals.F90:34-35`), `SIGN`.

---

## 6. OpenMP regions

All in this module family are element-wise `!$OMP PARALLEL DO SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(...)`, no reductions, no atomics, no critical sections:
* `hmap_new_auxvar` (`hmap.F90:136-141` and the per-type blocks `:150-...`): `DO i=1,nzeta`, `PRIVATE(i)`, each iteration writes `xv(i)`.
* `hmap_axisNB_eval_all` (`hmap_axisNB.F90:652,663,674`) and `hmap_frenet_eval_all` (`hmap_frenet.F90:459,470,481`): `COLLAPSE(3)`, `PRIVATE(i,j,k)`.
* `c_hmap` default `*_aux_all` functions (`c_hmap.F90`, loops over `i=1,np`): not used.
* The `eval_TNB` and `init_aux` functions are called inside parallel regions (`hmap_new_auxvar`), and thus must be thread-safe: they only use local variables and read-only `sf` (the `fb_hat%eval` function allocates its result on the stack). `test_called` (module variable) is only written by the tests.
* Callers that have reductions involving hmap output: `mhd3d_evalfunc.F90:~314-327` `REDUCTION(min:min_detJ) REDUCTION(max:max_detJ)` (order independent), and `:1152` `REDUCTION(+:DX1_nn,DX2_nn)` around `eval_Jh_dq` (free boundary only: floating point sum, order depends on the thread count; with one thread it is a plain sequential sum over `i_mn`).

The hmap results are therefore independent of the number of threads. Only the BLAS used by `eval_TNB` could introduce thread-dependent behaviour (it does not for 3xN DGEMV with a threaded BLAS in practice, but see Q1).

---

## 7. Module/global state, initialisation order, compile-time options

* Module-level state: `hmap_axisNB.F90:107` `LOGICAL :: test_called=.FALSE.` and `hmap_frenet.F90:~104` `LOGICAL :: test_called` (module variable, only for tests). No other module-global data. Everything else is in the `hmap` object (`MHD3D_vars::hmap`, ALLOCATABLE scalar) and in the auxvar array `MHD3D_vars::hmap_auxvar` (`mhd3d_vars.F90:44-49`).
* Finalizers: `hmap_axisNB_free` (`:303-325`) deallocates `zeta, xyz, Nxyz, Bxyz, *_hat_modes`, `nc`; frenet `hmap_frenet_free` (`:207-225`) the four coefficient arrays.
* Order in `InitMHD3D` (`mhd3d.F90`): (1) read `which_init`; (2) `which_hmap=GETINT("which_hmap",Proposal=1)` + `hmap_new` (netCDF read, fit, checks happen here, `:138-139`); (3) `nfp_loc` from `hmap%nfp` if set (`:140-144`); (4) later, after `X1_mn_max` etc. are known: `mn_nyq` using `hmap%n_max` (`:239/:249`), base creation with `nfp_loc` (`base_new` calls, `fbase` for X1, X2, LA); (5) `hmap_new_auxvar(hmap,X1_base%f%zeta_IP,hmap_auxvar,.FALSE.)` (`:275`) needs `X1_base`, so it can only be computed after the base exists; (6) `EvalAux` -> `eval_all` repeatedly. The data inside hmap (`xyz_hat_modes` etc.) is never modified after init.
* Compile-time option `GVEC_FIX_HMAP` (CMake option; the CMake files are NOT in `upstream/`, only referenced in `python/gvec/util/util.py:23-24` as `opts.GVEC_FIX_HMAP`) sets the preprocessor macro `PP_WHICH_HMAP` (`defines.FPP:55`). `defines.FPP:56-87` maps it to `PP_MOD_HMAP / PP_T_HMAP / PP_T_HMAP_AUXVAR` (ids 1,3,10,20,21 at `:57-81`). If defined, then: `hmap` is declared with the concrete type (non-polymorphic, no dynamic dispatch, `mhd3d_vars.F90:44-46`), `hmap_new` only accepts that id and aborts for any other (`hmap.F90:71-76`), `hmap_new_auxvar` aborts if `hmap%which_hmap/=PP_WHICH_HMAP` (`:133`), and the aux array is `TYPE(...)` rather than `CLASS(...)`. If undefined: `PP_T_HMAP` = `c_hmap`, polymorphic. Numerically both builds execute the same arithmetic (same source routines). For the C port a fixed-id build has no purpose except static dispatch (8.1).

---

## 8. Porting notes for C

### 8.1 Polymorphism

Only two ids matter, so the simplest faithful design is a tagged struct and a `switch` on `which_hmap`, with per-id functions that mirror the Fortran ones. Suggested layout:

```c
typedef struct hmap_axisNB_aux { double zeta; int do_2nd;
  double X0[3],T[3],N[3],B[3],Np[3],Bp[3],Tp[3],Npp[3],Bpp[3],NxB[3],NpxB[3],NxBp[3];
  double BB,NN,NB,BpN,BpB,NpN,NpB; } hmap_axisNB_aux;
typedef struct hmap_frenet_aux { double zeta; int do_2nd;
  double lp,kappa,tau,sigma,lp_p,kappa_p,tau_p; double X0[3],T[3],N[3],B[3]; } hmap_frenet_aux;

typedef struct hmap {
  int which_hmap;              /* 20 or 21 */
  int nfp, n_max;              /* c_hmap fields, nfp=-1 means unused */
  union { struct hmap_axisNB_d *nb; struct hmap_frenet_d *fr; } d;
} hmap_t;
```

Prefer a separate struct-of-arrays auxvar container for the batch routine (8.3) and keep the scalar AoS struct only for the pointwise `*_aux` routines used by lambda init, post-processing and Python entry points. If function pointers are wanted (like the PORT_PLAN note), use a vtable with the same nine deferred slots as 1.2, plus `new_aux`; set it once from `hmap_new`. A `switch` is faster in the inner kernel because `eval_all` is the only hot path and its inner kernel can be static.

### 8.2 Suggested C API

```c
int  hmap_new(hmap_t **h, int which_hmap, const gvec_params *p);     /* reads hmap_* params, runs 4.1 / 4.7 init */
void hmap_free(hmap_t *h);
int  hmap_new_aux(const hmap_t*, int nz, const double *zeta, int do_2nd, hmap_aux **xv); /* OMP over nz */
void hmap_eval_all(const hmap_t*, const int ndims[3], int dim_zeta, const hmap_aux *xv,
                   const double *q1,const double *q2,const double *dX1_dt,const double *dX2_dt,
                   const double *dX1_dz,const double *dX2_dz,
                   double *Jh,double *g_tt,double *g_tz,double *g_zz,
                   double *Jh_dq1,double *g_tt_dq1,double *g_tz_dq1,double *g_zz_dq1,
                   double *Jh_dq2,double *g_tt_dq2,double *g_tz_dq2,double *g_zz_dq2,
                   double *g_t1,double *g_t2,double *g_z1,double *g_z2,double *Gh11,double *Gh22);
void hmap_eval(const hmap_t*, const double q[3], double x[3]);
void hmap_eval_dxdq(const hmap_t*, const double q[3], const double qv[3], double out[3]);
void hmap_get_dx_dqi(const hmap_t*, const double q[3], double d1[3], double d2[3], double d3[3]);
void hmap_get_ddx_dqij(const hmap_t*, const double q[3], double d11[3],double d12[3],double d13[3],double d22[3],double d23[3],double d33[3]);
double hmap_eval_Jh(const hmap_t*, const double q[3]);         /* aborts like Fortran if Jh<1e-8 */
double hmap_eval_Jh_dq(const hmap_t*, const double q[3], const double qv[3]);
double hmap_eval_gij(const hmap_t*, const double qL[3], const double qG[3], const double qR[3]);
double hmap_eval_gij_dq(const hmap_t*, const double qL[3], const double qG[3], const double qR[3], const double qv[3]);
/* aux variants: same names with _aux and (q1,q2,xv) instead of q[3] */
```

Array layout: keep the Fortran memory order (index `i + n1*(j + n2*k)`, `i`=theta fastest) so that data dumps and the `(mn_IP,nGP)` module arrays map one to one. All 24 pointers refer to arrays with `n1*n2*n3` doubles.

Errors: Fortran `abort()` in `eval_Jh` (id 21 `Jh<1e-8`; id 20 `kappa<1e-8`, `Jh<1e-8/1e-12`), in `init_aux` (id 20 `kappa<1e-8`), and in init checks. Keep them as hard errors with the same condition strings.

Init: netCDF read into `xyz[3][N]` from `file[c][i]` (3.2). `transform_to_hat`, `initDOF`: implement `fb_hat` specialised to `m_max=0`: no general `fbase` needed for hmap. Mode order and `-sin` sign convention in 2.1 must be kept (or consistently changed in fit and evaluation, which changes nothing numerically except rounding).

### 8.3 Batching `eval_all_e` (18 % of 1-thread runtime, ~4 M calls in the 100-iteration test)

Facts that make batching safe: points are independent; the only per-zeta data are the 13 `xv` fields listed in 4.4; the call site always has `dim_zeta=2` (`mhd3d_evalfunc.F90:302`). In the production call, for each `(k, j)` pair the 13 `xv(j)` values are constants for the whole theta-line `i=1..mn_nyq(1)`.

Recommended kernel (bit-compatible with Fortran if the arithmetic expression order is kept):

```c
for (k...) for (j...) { const aux_t *a = &xv[j];   /* hoist the 13 constants out of the i-loop */
  #pragma omp simd
  for (i...) { idx = i + n1*(j + n2*k);  /* body = exact translation of 4.4 */ } }
```

Rules to keep results identical to the Fortran:
1. Write each expression with the same parenthesisation and operand order as in 4.4/4.7 (`Tq=(T+q1*Np)+q2*Bp`, `SUM` as `(a1*b1+a2*b2)+a3*b3`).
2. Compile without `-ffast-math`; set `-ffp-contract=off` unless the Fortran reference was built with FMA contraction enabled (then use `-ffp-contract=fast` with the same `-march`, and compare also with a tolerance). See Q1.
3. SIMD over `i` (different points) is allowed, it does not reassociate within a point.
4. Do not precompute `N.T`, `N.Np`, `N.Bp` (so that `Gh31 = NT + q1*NNp + q2*NBp`) in the first, verification-grade version. It changes rounding (about 1 ulp). It is the obvious optimisation for later: `Gh31, Gh32, Gh33, Jh` then become scalar polynomials in `q1,q2` with per-zeta coefficients (about 12 coefficients instead of 3-vectors), cutting flops from about 100 to about 40 per point and removing the loads of 13 vectors. Gate it behind a flag and validate with a relative tolerance (section 9 comparison tool).
5. Output arrays are written element-wise; write each of the 18 outputs once. For id 20 the kernel has about 40 flops per point and 4 constants (`lp, tau, sigma*kappa`) per zeta.

Structure-of-arrays aux (`xv_NN[nz], xv_N[3][nz], ...`) is better for SIMD when the zeta line is the inner loop, but `dim_zeta=2` makes zeta the middle index, so AoS-per-zeta plus scalar broadcast (as above) already gives unit-stride loads on the 6 input and 18 output arrays. Keep AoS.

---

## 9. Dump points for verification

`dump(name, array)` calls proposed for the instrumented Fortran copy (`~/gvec_dbg`). "=" gives exact shape in column-major order.

| # | File:line | Routine | Variable(s) | Shape |
|---|---|---|---|---|
| 1 | `hmap_axisNB.F90:166` (after `ReadNETCDF`) | `hmap_axisNB_init_params` | `sf%nfp, sf%nzeta` (int); `sf%zeta`; `sf%xyz`, `sf%Nxyz`, `sf%Bxyz` | `(nzeta)`; `(3,nfp*nzeta)` x3 |
| 2 | `:176` | same | `sf%sgn_rot` (int); `:183` `sf%n_max` (int) | scalar |
| 3 | `:206` (after cosz, sinz loop) | same | `cosz`, `sinz` | `(nzeta*nfp)` |
| 4 | `:279-281` inside `transform_to_hat` before `initDOF` | `transform_to_hat` | `to_hat` (3 calls: xyz, Nxyz, Bxyz) | `(3,nzeta*nfp)` |
| 5 | `:209` (after the three `transform_to_hat`) | `init_params` | `sf%xyz_hat_modes`, `sf%Nxyz_hat_modes`, `sf%Bxyz_hat_modes` | `(3,2*n_max+1)` x3 |
| 6 | `fbase.F90:1263` (after `snorm_base*DOFs` in `fBase_initDOF`) | `fBase_initDOF` | `x_IP_shift` (before projection), `DOFs` | `(2,nzeta)`, `(modes)` |
| 7 | `:226-232` loop `i=1..97` | `init_params` | `Jh` per `i` (`min_Jh`, `max_Jh`) | scalars |
| 8 | `:1295` (after the DGEMVs) | `eval_TNB` | `base_x, base_dxdz, base_ddxdzz`; `X0_hat, N_hat, B_hat, T_hat, Np_hat, Bp_hat, Tp_hat, Npp_hat, Bpp_hat` | `(modes)` x3, `(3)` x9 |
| 9 | `:1342` (before `END SUBROUTINE`) | `eval_TNB` | `zeta` (in), `X0,T,N,B,Np,Bp,Tp,Npp,Bpp` | `(3)` each. Call it with a fixed list of ~20 zeta values including `0`, `zeta(1)` and `2pi/nfp` |
| 10 | `:366` (end of `init_aux`) | `hmap_axisNB_init_aux` | all fields of `xv` | 44 doubles per zeta |
| 11 | `:686` (end of `eval_all`), or `mhd3d_evalfunc.F90:308` (best, covers the real call) | `hmap_axisNB_eval_all` / `EvalAux` | inputs: `ndims(3)`, `dim_zeta`, `X1_IP_GP, X2_IP_GP, dX1_dthet, dX2_dthet, dX1_dzeta, dX2_dzeta`; outputs: `J_h, g_tt, g_tz, g_zz, Jh_dq1, gtt_dq1, gtz_dq1, gzz_dq1, Jh_dq2, gtt_dq2, gtz_dq2, gzz_dq2, g_t1, g_t2, g_z1, g_z2, Gh11, Gh22` | inputs and outputs `(mn_nyq(1)*mn_nyq(2), nGP)` (= `(mn_IP, nGP_str:nGP_end)`). Dump at first call and at iterations 1, 2, 10 |
| 12 | `mhd3d.F90:275` (after `hmap_new_auxvar`) | `InitMHD3D` | `X1_base%f%zeta_IP`, `hmap_auxvar(:)%zeta` (and fields) | `(mn_nyq(2))` |
| 13 | `mhd3d.F90:239/249` | `InitMHD3D` | `hmap%n_max`, `mn_nyq(1:2)` | ints |
| 14 | `hmap_frenet.F90:~1226` (end of `eval_X0_fromRZ`) | `eval_X0` | `zeta`, `X0, X0p, X0pp, X0ppp, X0p4` | `(3)` each |
| 15 | `hmap_frenet.F90:1262-1267` | `eval_fourier1d` | `x, xp, xpp, xppp, xp4` for (rc,rs) and (zc,zs) | scalars |
| 16 | `hmap_frenet.F90:422` (end of `init_aux`) | `hmap_frenet_init_aux` | all `xv` fields (`lp,kappa,tau,sigma,lp_p,kappa_p,tau_p,X0,T,N,B`) | per zeta |
| 17 | `hmap_frenet.F90:492` (end of `eval_all`) | `hmap_frenet_eval_all` | same 6 in + 18 out as #11 | same |
| 18 | pointwise: `pygvec/state.F90:900-901`, `:1161-1163` | | `eval`, `get_dx_dqi`, `eval_Jh_dq` results | `(3)` per point |

Suggested minimal comparison set to validate the port: items 1, 5, 9, 10, 11 for id 21, and 14, 16, 17 for id 20. Use bitwise equality for 1-4 and 9 only if BLAS is the reference one (Q1); otherwise relative tolerance about 1e-14 for 5-11, and also compare in "ulps" to detect FMA differences.

---

## 10. Open questions

* **Q1. Build flags and BLAS of the reference run.** `DGEMV` result order (6 calls of `3 x modes` per `eval_TNB`) depends on the BLAS: reference BLAS and OpenBLAS differ in accumulation order and FMA. gfortran also contracts `a*b+c` to FMA by default when `-march` supports it (default `-ffp-contract=fast`), which changes the rounding of every polynomial in `eval_all_e`. The CMake files are not in `upstream/`. Need: the compiler, optimisation flags (`-O2/-O3`, `-march=native`, `-ffast-math`?), and BLAS library of the reference run. Without this a bitwise match is not guaranteed; plan for ulp-level comparison.
* **Q2. File `zeta(:)` vs equidistant assumption.** The fit uses `zeta(1)` plus the equidistant spacing `2pi/(nzeta*nfp)` and ignores `zeta(2:nzeta)` (`fbase.F90:1250-1253`). `CheckFieldPeriodicity` and `cosz/sinz` use the file's `zeta(i)`. If the file has non-equidistant samples the code silently produces a wrong fit. Do we want to add a check (it would be a behaviour change)?
* **Q3. `sgn_rot` for `nfp<=2`.** It is hard-coded 1 (`:169`). For `nfp=2` the geometry is the same for +1 and -1, but the hat decomposition (and therefore the Fourier modes) is different. If the file was written with `sign_rot=-1`, `nfp=2` produces a different but consistent representation. Fine for the port, only to be aware of it.
* **Q4. `nfp=1` index risk.** The `nfp>2` guard protects `xyz(:,1+nzeta)`. For `nfp=1` `CheckFieldPeriodicity` still evaluates at `zeta+2pi` (periodic extension), OK.
* **Q5. Uninitialised `Tp, Npp, Bpp` / `lp_p...`** when `do_2nd_der=.FALSE.`, and `eval_*_dq_aux` / `get_ddx_dqij_aux` use them without check (comment "needs auxvar with do_2nd_der=.TRUE., not checked"). Callers I found respect it (`mhd3d_visu.F90:363`, `pygvec/state.F90:1023,1137,1188`, `sfl_boozer.F90:121`). C should zero-init and optionally assert.
* **Q6. `eval_Jh` abort threshold differences.** id 21 `Jh<1e-8`; id 20 `kappa<1e-8` and `Jh<1e-8` (in `eval_Jh`) but `Jh<1e-12` (in `eval`, `eval_dxdq`). `eval_all` and `*_aux` have no check. Keep as is. Note also that init (`:234`) only aborts for `min_Jh<0`, not for 0 `<` Jh `<` 1e-8.
* **Q7. `PORT_PLAN.md` line numbers/files.** It states `hmap_frenet` has 1 683 lines for ids 20 and 21; the actual split is frenet 1683 (id 20), axisNB 1807 (id 21). Should be corrected in the plan.
* **Q8. Coverage of the test routines.** `hmap_*_test` (testlevel>=1/2) are off by default (`globals.F90:40`, `testlevel=-1`) and call finite differences. Do we port them? They are useful as unit tests of the C code (first-derivative identities `eval_dxdq = get_dx_dqi`, `eval_gij = dxdq.dxdq`, FD of `Jh` and `gij` with `epsFD=1e-8`, tolerance 1e-4), but not needed for production.
* **Q9. `axis/n_max` in the file is ignored; only `axis/nzeta` is used** (`n_max=(nzeta-1)/2`). For even `nzeta`, the file's `n_max` equals this value too (python writes `(nzeta-1)//2`). OK, but if someone writes a file with a lower `n_max`, Fortran would still use `(nzeta-1)/2`.
* **Q10. Integer overflow in id 20.** `xn**4` and `xn*xn` are default INTEGER (32 bit). For `n*nfp > 215` `xn**4` overflows. Not relevant for production (small `n_max`), but C should use `double` or `int64`, which would differ from Fortran only in that overflow case.
* **Q11. `hmap_new_auxvar` with the fixed-hmap macro**: `xv(i)=PP_T_HMAP_AUXVAR(hmap,zeta(i),do_2nd_der)` uses the structure constructor interface `hmap_*_init_aux`. Nothing else needs porting there.
* **Q12. Restart/post-processing path** re-runs `hmap_new` and thus requires `hmap_ncfile` to be resolvable from the working directory again (`readstate.F90:160-166`). In the port, store the file path in the state file or keep the same behaviour?
