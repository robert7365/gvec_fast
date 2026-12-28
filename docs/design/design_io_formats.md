# GVEC C port: I/O formats design

Sources (upstream/src): restart/restart.F90, readstate/readstate.F90, output/output_csv.F90, output/output_netcdf.F90, output/write_modes.F90, output/output_vars.F90, io_netcdf.F90, functionals/mhd3d/mhd3d_minimize.F90 (logMinimizer writer, found there, not in output/).
Checked against a real sample: `gvec_ref/frenet_QH_nfp7_untwisted/*State_0000_00000100.dat` (first 14 lines) and `logMinimizer_*.csv` (first 3 lines).

## 1. State file (.dat)

**Name**: `WRITE(FileString,'(A,"_State_",I4.4,"_",I8.8,".dat")') TRIM(ProjectName), outputLevel, fileID`
e.g. `GVEC_Frenet_QH_NFP7_UNTWISTED_State_0000_00000100.dat`. Written in the CWD with `STATUS='REPLACE'`, by MPI root only. `ProjectName` is CHARACTER(100), default `"GVEC"` (GETSTR 'ProjectName'). `outputLevel` starts at 0 (InitOutput) and becomes `outputLevel_r+1` after a restart. `fileID` is the iteration count passed by the caller. Before writing, `EvalTotals(dofs,vol,surfAvg)` is called; `a_minor=sqrt(surfAvg/pi)`, `r_major=vol/(2*pi*surfAvg)`.

Every line is one Fortran record (`\n` terminated, no wrap). `*(X,:,",")` means unlimited repetition, comma between items only (no trailing comma). Comment lines are plain `(A)` and are **fixed strings** (copy verbatim, including the `#` padding; a reader skips them anyway).

| # | Content | Format | Example (sample file) |
|---|---|---|---|
| 1 | `## MHD3D Solution... outputLevel and fileID:` | A | |
| 2 | outputLevel, fileID | `(I4.4,",",I8.8)` | `0000,00000100` |
| 3 | `## grid: nElems, gridType ####...` (113 chars, see sample) | A | |
| 4 | nElems, grid_type | `(*(I8,:,","))` | `       2,       0` |
| 5 | `## grid: sp(0:nElems)` | A | |
| 6 | sp(0..nElems), nElems+1 values, from `X1_base%s%grid%sp` | `(*(E23.15,:,","))` | `  0.000000000000000E+00,  0.500000000000000E+00,  0.100000000000000E+01` |
| 7 | `## global: nfp,degGP,mn_nyq(2),hmap ####...` | A | |
| 8 | nfp, degGP, mn_nyq(1), mn_nyq(2), which_hmap (5 ints) | `(*(I8,:,","))` | `7,7,17,137,20` (padded to I8) |
| 9 | `## X1_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ####...` | A | |
| 10 | X1: nbase, deg, continuity, modes, sin_cos, excl_mn_zero (6 ints) | `(*(I8,:,","))` | `7,5,4,140,2,0` |
| 11-12 | same pair for X2 (header says `X2_base:`) | | |
| 13-14 | same pair for LA (header `LA_base:`) | | |
| 15 | `## X1: m,n,X1(1:nbase,iMode) ####...` | A | |
| 16.. | one line per mode `iMode=1..X1 modes`: m, n, then nbase coefficients `X1(1:nbase,iMode)` | `(2(I8,","),*(E23.15,:,","))` | |
| | `## X2: m,n,X2(1:nbase,iMode) ####...` then X2 modes lines | same | |
| | `## LA: m,n,LA(1:nbase,iMode) ####...` then LA modes lines | same | |
| | `## at X1_base IP point positions (size nBase): spos,phi,chi,iota,pressure  ####...` | A | |
| | nBase lines (nBase of X1): s_IP(is), Phi, chi, iota, pres, each evaluated by `*_profile%eval_at_rho(s_IP(is))` | `(*(E23.15,:,","))` | 5 values |
| | `## a_minor,r_major,volume  ####...` | A | |
| last | a_minor, r_major, vol | `(*(E23.15,:,","))` | 3 values |

Notes for exactness:
- m, n are `Xmn(1,iMode)`, `Xmn(2,iMode)`; n is the **full** toroidal mode number (multiple of nfp), not n/nfp. The reader divides by nfp only to build `mn_max`.
- Array order: modes in `iMode` order of the fbase (sin range first or cos range first per `sin_cos`, as produced by fbase init; port must reproduce the identical mode ordering), inner index is the radial spline dof 1..nbase. The 2D array `X(nbase,modes)` is Fortran column-major; in C store `X[iMode*nbase + ib]` so a mode line is contiguous.
- The `2(I8,",")` item is followed by the real list with a comma before the first real (comma comes from the `","` literal after the second I8), so a mode line looks like `       0,       0,  0.xxxE+00,  0.xxxE+00,...`.
- `sin_cos` codes: `sin_cos_map(i)` (1=_SIN_, 2=_COS_, 3=_SINCOS_ as in fbase.F90, to be confirmed in fbase.F90 `sin_cos_map`; sample X1 has sin_cos=2 and X2 sin_cos=1, matching QH stellarator, X1 cos, X2 sin). `excl_mn_zero` is `MERGE(1,0,flag)`.
- Gridtype is the integer of `sgrid%grid_type`.
- Only MPI root writes.

## 2. Restart read

`RestartFromState(fileString,dofs_r)` calls `ReadState(FileString, hmap_in=hmap)`:

1. If the file does not exist: abort with `FileNotFoundError` (message `STATEFILE: <name> DOES NOT EXIST!!`). Opened `STATUS='OLD',ACTION='READ'`.
2. List-directed reads (`READ(u,*)`), so any whitespace/comma separation, any real notation (`1.0D0`, `1e-3`) and multi-line records are accepted. The C reader must be token based per record: the comment lines are consumed by an empty `READ(u,*)` (skips exactly one line). Order read: line 2 (`outputLevel_r,fileID_r`), nElems/grid_type, sp(0:nElems), `nfp,degGP,mn_nyq(2),which_hmap`, three base-info lines (`nBase,deg,cont,modes,sin_cos,excl_mn_zero`), X1/X2/LA mode lines (`m,n` plus nbase reals), profile lines (5 reals per X1 nbase), `a_minor,r_major,volume`. Header comment text is **not** checked.
3. hmap: `hmap_new(hmap_r, which_hmap_r, hmap_in=hmap)`. Check: `hmap_r%nfp /= -1 .and. hmap_r%nfp /= nfp_r` aborts with `nfp from restart file does not match to nfp used in hmap.`
4. Build the restart grid `sgrid_r%init(nElems_r,grid_type_r,sp_r)`, and bases: `mn_max_r = (max m, max n / nfp)` from the read modes, `sbase_new(sbase_prof, X1_deg_r, X1_cont_r, sgrid_r, degGP_r)` (profiles use X1's spline type), `base_new(X?_base_r, deg_r, cont_r, sgrid_r, degGP_r, mn_max_r, mn_nyq_r, nfp_r, sin_cos_map(sin_cos_r), excl_mn_zero_r==1)`.
5. Profiles: phi, iota, pressure `profiles_IP(:,2,4,5)` are converted to spline dofs with `X1_base_r%s%initDOF`. **chi from the file is ignored.** It is recomputed: `phi_edge = phi_spl(1)`, `chi(1)=0`, for each interval of the IP points, Gauss-Legendre quadrature with degGP_r+1 points of `iota(s)*2*s*phi_edge`, cumulative; then `initDOF(chi_IP)`. (Note the local variables `chi_int,iota_int,phi_edge,ds,w_GP,s_GP` are default REAL for `chi_int,iota_int,phi_edge,ds` = single precision except `w_GP,s_GP,chi_IP`; see section 7.) a_minor, r_major, volume are read into ReadState_Vars and unused here.
6. Back in RestartFromState: `outputLevel = outputLevel_r + 1`; `sgrid%compare`, `X?_base%compare` give sameX1/X2/LA (only used for the log message `restart from other configuration` vs `from same configuration`; note the literal `\n` in the format string is printed as backslash-n).
7. `dofs_r%X1 = X1_base%change_base(X1_base_r, X1_r)`, likewise X2, LA. Then `Finalize_ReadState` frees everything (only root runs this: `IF(.NOT.MPIroot) RETURN`).

**Different resolution** (`base_change_base`, base.F90:167): two steps, in this order:
- Fourier first (`fBase_change_base`, iterDim=1, per radial dof, result `tmp(nbase_old, modes_new)`). If all 5 compare conditions (mn_max, nfp, modes, sin_cos, excl_mn_zero) are equal: plain copy. Otherwise: abort if `nfp` differs (`different nfp found, cannot change base!`); abort for sin<->cos (allowed only if one side is sin_cos); then the new array is zeroed and for each new mode (sin range, then cos range, by `sin_cos`) with `m<=m_max_old` and `|n/nfp|<=n_max_old`, the data of the old mode with the same (m,n) is copied (via a lookup table `modeMap(0:mn_max(1), -mn_max(2):mn_max(2))`). New modes above the old range stay 0; old modes above the new range are dropped (cutoff). No interpolation in (theta,zeta).
- Radial second (`sBase_change_base`, iterDim=2). If the sbase compares same (grid same, nbase, deg, continuity equal and same spline/discrete type): copy. Otherwise for each new IP point `sf%s_IP(iIP)`: locate the element and evaluate the old spline at it (`old_sbase%eval`, `evalDOF_base`) for every mode, then `sf%initDOF(gIP(:,mode))` (interpolation solve with the new Greville IP matrix). So coefficients are not mapped but the spline is **evaluated** on the new interpolation points and the new B-spline dofs are solved from the point values (exact if the new space contains the old one).
- The new base `X1_base` etc. are those of the current run; restart and current run must have equal `nfp`. A different `hmap` is not checked except for nfp.

C port needs: fbase mode table builder with identical ordering, sbase `eval`, `evalDOF_base`, `initDOF` (LU of the interpolation matrix), `base_compare`. The restart round trip with identical bases must give the **bitwise identical** copy path.

## 3. logMinimizer CSV

File name: `WRITE(FileString,'("logMinimizer_",A,"_",I4.4,".csv")') TRIM(ProjectName), outputLevel` (e.g. `logMinimizer_GVEC_Frenet_QH_NFP7_UNTWISTED_0000.csv`). Written by `StartLogging_MHD3D` (`STATUS='REPLACE'`) and `Logging_MHD3D` (appends; if the unit is not open, `STATUS='OLD', ACCESS='APPEND'`, the gfortran extension, i.e. open for append). This is **not** `WriteDataToCSV`.

**Header line** (one record, built with `ADVANCE="NO"` pieces, all strings fixed, then `WRITE(u,'(A)') ' '` ends it, so the header ends with `... ` a trailing **space** before the newline):

```
"#iterations","runtime(s)","min_dt","max_dt","W_MHD3D","min_dW","max_dW","sum_dW","normF_X1","normF_X2","normF_LA"
```
then, in this order, each only if the condition holds:
- minimizer is `t_accelerated_gradient_descent_vars`: `,"tau","normV_X1","normV_X2","normV_LA"`
- `doCheckDistance`: `,"max_Dist","avg_Dist"`
- `doCheckAxis`: `,"X1_axis_0","X2_axis_0","X1_axis_1","X2_axis_1"`

Sample header (no accel. GD, no distance, with axis): `"#iterations",...,"normF_LA","X1_axis_0","X2_axis_0","X1_axis_1","X2_axis_1" ` (trailing space).

**Data lines**: `(*(e23.15,:,","))`, so `E23.15` per item separated by `,` (no spaces, but each number is right-justified in 23 columns, so the visible gap is the padding), line starts with 2 spaces for positive values. Values in order (nLogDat max 25):
1. iter (REAL), 2. runtime(s), 3. min_dt_out, 4. max_dt_out, 5. W_MHD3D, 6. min_dW_out, 7. max_dW_out, 8. sum_dW_out, 9-11. `Fnorm(1:3)`, then tau, `Vnorm(1:3)` (accel only), then `maxDist,avgDist`, then `RESHAPE(Pos,(/4/))` (X1,X2 at zeta=0, then X1,X2 at zeta=pi/nfp).
- Line 1 (start): `0, 0, dt, dt, W_MHD3D, 0,0,0, Fnorm(1:3), [tau,Vnorm], [0,0], [Pos]`. Verified in sample.
- `runtime_ms = MAX(0, SUM((timeArray(5:8) - StartTimeArray(5:8)) * (/360000,6000,100,1/)))`, value logged `runtime_ms/100`. (DATE_AND_TIME values 5..8 = hour,minute,second,millisecond. The weights are hundredths-of-a-second for h/m/s but 1 for ms, so the ms term is 10x too small... see section 7. Reproduce exactly. Runtime is not reproducible byte-wise anyway.)
- Python reading: assumed pandas-like CSV reading with the quoted header; trailing space in header is harmless.

## 4. netCDF output / IO helpers

`MODgvec_IO_NETCDF` (`t_ncfile`), compiled only `#if NETCDF`; without it the routines abort (`BUILD_NETCDF=OFF`) and `WriteDataToNETCDF` just prints `OMIT WRITING...` and returns. All calls are root-only (abort if not MPIroot when MPI).

C API to mirror (struct `ncfile {int nc_id, ioError; bool isopen; char rwo_mode; char filename[255];}`):

| Fortran | C |
|---|---|
| `ncfile_init(sf,Filename,rwo)` | `ncfile_init(nc,filename,mode)`; modes `r`=`NF90_NOWRITE`, `w`=`NF90_WRITE` (existing), `o`=`nc_create(...,NC_64BIT_OFFSET)` (CDF-2, **not** netCDF4/HDF5) |
| `openfile`, `closefile`, `free` | open (no-op if open), `nc_close`, close + reset |
| `enter_groups(varname)` | split at `/`, `nc_inq_ncid` for each group (read/in "r" mode; groups are never created by writers here); returns grpid, varname, exists |
| `var_exists` | enter_groups + `nc_inq_varid` |
| `get_var_ndims`, `get_var_dims(var, ndims, transpose)` | `nc_inq_varndims`, dims (reversed if transpose; default true as Fortran vs C dim order) |
| `get_scalar` (int or real) | `nc_get_var_int/double` |
| `get_array` (int/real 1D-4D with transpose flag) | `nc_get_var_*` on the C order, Fortran-order result by transpose (default transposes) |
| `def_dim(name,len,&dimid)` | `nc_def_dim` |
| `end_def_mode` | `nc_enddef` |
| `put_scalar(var,mode,int_in/real_in)` | mode 1: `nc_def_var(NC_INT / NC_DOUBLE)` scalar; mode 2: inq varid + `nc_put_var` |
| `put_attr_char(var,n,names,values)` | `nc_put_att_text` for each (trimmed) |
| `put_char(var,dimid,mode,char_in)` | mode 1 `NC_CHAR` var over dimid; mode 2 put text |
| `put_array(var,ndims,dims,dimids,mode,transpose,int_in/real_in)` | mode 1: define with `NC_INT/NC_DOUBLE` and dimids **reversed** if transpose (default true); mode 2: write data (for transpose, reshape from Fortran order to C order). Up to 4 dims, else abort `ndims_var>4 not implemented yet in io_netcdf` |
| `handle_error` | on `ioError != NOERR` abort with `netCDF error: '<strerror>' when <msg>` (TypeInfo `FileNotFoundError` for open failures else `netCDF_error`) |

Because dim order is reversed when transposing, a Fortran array `A(vecdim, n1, n2, n3)` appears in the file as dims `(n3,n2,n1,xyz)` (C order, last dim fastest = xyz). In C simply define dims in that reversed order and store data with xyz fastest, which is the same memory layout as Fortran, so no copy/transposition is needed for the default case.

`WriteDataToNETCDF(dim1,vecdim,nVal,ndims,DimNames,VarNames,Coord,Values,FileString,coord1,coord2,coord3,CoordNames,attr_values,attr_coords)` creates `<FileString>.nc` (mode `o`):
1. `def_dim("xyz",vecdim)`, then one dim per `DimNames(i)` of size `ndims(i)`.
2. Two passes (`def_put_mode=1` define, `=2` after `end_def_mode` put):
   - `pos(xyz, dims...)` real; attrs: `coordinates = "xyz <coordname1> <coordname2> ..."` (CoordNames if given, else DimNames), `long_name="position vector"`, `symbol="\mathbf{x}"`.
   - Variables loop `iVal=1..nVal`: variable `VarNames(iVal)` is a **vector** if (vecdim=3) name ends in `X` and next two names equal `<stem>Y`, `<stem>Z` (vecdim=2: X,Y; the check uses `INDEX(name_Y(:StrLen), stem//"Y")`); it is then stored as one variable named `<stem>` with dims `(xyz, dims...)` using `Values(iVal:iVal+vecdim-1,:)` and `iVal` skips the others. Otherwise scalar variable over `dims`. Each gets attr `coordinates = " <coordname1> <coordname2> ..."` (note leading space, built from `""//" "//name`), and if `attr_values` present: `long_name = attr_values(iVal,1)`, `symbol = attr_values(iVal,2)`. (Note for vectors, the attr row used is `iVal` after the increment, i.e. that of the **last** component, see section 7.)
   - If `coord1/2/3` present: 1D real variable named `CoordNames(i)` (or DimNames) over dim i; attrs (`attr_coords(i,1:2)` as `long_name`, `symbol`) written in the define pass.
   - `xyz` as `NF90_CHAR` over the xyz dim with the 3-char value `"xyz"`; attrs `long_name="cartesian vector components"`, `symbol="\mathbf{x}"`.
3. `nc%free()`.
Callers for 1D profiles pass `VarNames` etc. from the visu code (out of scope, see mhd3d_visu.F90, hmap_frenet.F90).

Variable/file names that this scope fixes: `pos`, `xyz`, the DimNames/CoordNames given by callers, `<FileString>.nc`. Other variables come from callers (e.g. `visu_hmap_frenet.nc` in the sample).

**CSV helper** `WriteDataToCSV(VarNames, Values(nVal,nPlot), FileString, append_in, vfmt_in)`:
- `vfmt` default `e23.15` (CHARACTER(10)); callers also pass `E15.5`.
- Opens `REPLACE` (default) or `OLD`+`POSITION='APPEND'`. When appending, **the header is still written again** (no skip).
- Header: for names 1..n-1: `WRITE(u,'(A,1X,(","))',ADVANCE='NO') '"'//TRIM(name)//'"'` → `"name"` then 1 space? Edit: `A` outputs `"name"`, `1X` one space, then `","` literal comma. So `"name" ,"name2" ,"last"` hmm: sequence is `"name1" ,` for each of the first n-1, **space before comma**, no space after, then the last `"nameN"` + newline. Example: `"a" ,"b" ,"c"`.
- Data: for each plot point `iPlot`: `WRITE(u,'(*(<vfmt>,:,","))') Values(:,iPlot)+SIGN(1.0e-99,Values(:,iPlot))`. The literal `1.0e-99` is a **default (single) real** that underflows to 0 in gfortran, so in practice this adds ±0 (no change except sign of zero: `-0.0 + -0.0 = -0.0`). See section 7.
- `write_modes(fname,...)` just calls WriteDataToCSV with `VarNames_in(1:nVal),Values_in(1:nVal,:)` and the default format `e23.15` (all other branches are commented out). `minmaxval` is computed but unused.
- `Output`, `InitOutput`, `FinalizeOutput`: `InitOutput` only sets `ProjectName=GETSTR('ProjectName','GVEC')` and `outputLevel=0`. Others are empty. `output_vars`: `ProjectName` CHARACTER(100), `outputLevel` INTEGER.
- `restart_vars.F90`: `doRestart` LOGICAL and `restartfile` CHARACTER (not read in this analysis; trivial globals set in InitRestart; not opened in detail).

## 5. C printf equivalents for the Fortran edit descriptors

General: Fortran right-justifies in width w, fills with `*` on overflow. Reals are rounded correctly (round-half-even on exact binary value, same as glibc printf).

| Fortran | Use | C |
|---|---|---|
| `I8` | ints in state file | `"%8d"` |
| `I8.8` | fileID | `"%08d"` (gives 8 digits, width 8, leading zeros; overflow >8 digits → Fortran `********`, C prints all digits: guard) |
| `I4.4` | outputLevel | `"%04d"` (same overflow note; negative: `-001` in Fortran I4.4? negative uses sign + 4 digits = 5 chars > 4 → `****`. Not reachable) |
| `I4.2`, `I2.2` | date/time in stdout only | `"%4.2d"`,`"%02d"` (`%4.2d` valid in C: precision = min digits) |
| `A` | strings | `"%s"` |
| `1X` | space | `" "` |
| `L1` | logical | `T`/`F` |
| `Ew.d` (E23.15, E11.4, E21.14, E22.14, E15.5, E12.4) | reals | custom `fmt_fortran_E(buf,w,d,x)` below |
| `ES` | not used in scope | `"%.<d>E"` gives `d.dddE+xx` (ES has one digit before the point like C, so only width padding differs); 3-digit exponents print without `E` in Fortran (`1.5+100`), unlike C |

**Ew.d (Fortran default, scale factor 0)**: mantissa `0.dddd...` (a **leading `0.`**, then exactly d digits, value in [0.1,1)), then exponent field `E±zz`. C `%E` gives `d.ddd` in [1,10) so it must be converted. Algorithm:

```c
/* writes Fortran Ew.d for x into buf (size >= w+1); returns 0 or -1 if overflow */
int fmt_E(char *buf, int w, int d, double x) {
    char t[64]; int e;
    snprintf(t, sizeof t, "%.*E", d - 1, fabs(x));   /* d significant digits: D.DDD...E+XX */
    /* t = "D.<d-1 digits>E[+-]XX..." ; zero is "0.000..E+00" */
    char digs[40]; int n = 0;
    for (char *p = t; *p != 'E'; p++) if (*p != '.') digs[n++] = *p;   /* d digits */
    e = atoi(strchr(t,'E') + 1);
    if (x == 0.0) e = 0; else e += 1;                                   /* 0.D... * 10^(e+1) */
    int neg = signbit(x);          /* gfortran prints "-0.000E+00" for -0.0; keep */
    /* NaN/Inf: " NaN" / "Infinity" or "+Infinity" per width: handle separately */
    char ex[8];
    if (abs(e) <= 99)       snprintf(ex, sizeof ex, "E%c%02d", e < 0 ? '-' : '+', abs(e));
    else if (abs(e) <= 999) snprintf(ex, sizeof ex, "%c%03d",  e < 0 ? '-' : '+', abs(e));  /* 'E' dropped */
    else return -1;                                                                         /* fill with '*' */
    char body[80];
    snprintf(body, sizeof body, "%s0.%.*s%s", neg ? "-" : "", d, digs, ex);
    int len = strlen(body);
    if (len == w + 1) { /* Fortran drops the '0' before the point when it is the only thing that
                           does not fit ("-0.1E+00" -> "-.1E+00"); not needed for E23.15 */
        memmove(strchr(body,'0'), strchr(body,'0') + 1, strlen(strchr(body,'0')));
    } else if (len > w) { memset(buf, '*', w); buf[w] = 0; return -1; }
    snprintf(buf, w + 1, "%*s", w, body);
    return 0;
}
```
Facts:
- Exponent: `E±zz` (2 digits) for |exp|≤99, `±zzz` (no `E`) for 100..999, else asterisks. Values like 1e-99 times mantissa shift: `x=1.0E-99` → `0.1E-98`; the transition occurs at x≥1e99 → `0.1E+100` → printed `0.1000...+100`.
- E23.15: total content `[-]0.` + 15 digits + `E+00` = 21 (positive) or 22 chars, so there are **2 leading spaces for positive and 1 for negative** (verified in sample: `  0.223933322508677E+00`, ` -0.106321040624616E-02`). With a 3-digit exponent it is 1 char shorter, so one more space of padding.
- E11.4: `0.1234E+00` = 10 chars → 1 leading space (positive).
- E21.14: `0.12345678901234E+00` = 20 chars → 1 leading space. E22.14: 2 leading.
- Zero: `0.000000000000000E+00`. Negative zero: `-0.000000000000000E+00` in gfortran (C: signbit approach above matches).
- Rounding carry: for `%.{d-1}E` a mantissa of `9.99..95` rounds to `1.000E+01`; the exponent atoi picks up the carry, so `e+1` is right with no special case.
- Subnormals fine. NaN → `NaN` right-justified; ±Inf → `Infinity`/`+Infinity` (width dependent). Do not emit; treat as error in C or reproduce.
- Not byte-for-byte equal for: `%.*E` of values with `d` digits ≥ 17: not used.

Lists with `(*(E23.15,:,","))`: join with `","` between items, no trailing comma, newline after the last.
`(2(I8,","),*(E23.15,:,","))`: `"%8d,%8d,"` followed by the real list joined with `,`. (If there were zero reals there would be a trailing comma; nbase≥1 always.)
`'(A,1X,(","))'`: `"%s ,"`.

Reading: use a tokenizer splitting on commas, blanks, newlines; `strtod` after replacing `D`/`d` exponent by `E`; ints by `strtol`. Do not use `fscanf("%lf,")` field by field with fixed widths. Also note list-directed read in Fortran treats `/` as end of input and `r*c` repeat counts; the files never contain them.

## 6. Byte-identical round-trip test plan

1. **Format unit test** (`tests/test_fmt.c`): feed a table (zero, -0.0, 1, 0.1, 0.99999999999999995, 9.9999999999999995e-1, 1e-99, 1e99, 1e100, 1e-100, DBL_MAX, DBL_MIN, denormal, random 1e5 doubles over exponent range, 4 of each sign) to `fmt_E(23,15)`, `fmt_E(11,4)`, `fmt_E(21,14)`, `fmt_E(15,5)` and compare to a gfortran dump of the same values (small Fortran driver `write(*,'(E23.15)')`) once; store the golden file in the repo.
2. **Read -> write identity**: for each reference `*_State_*.dat` produced by Fortran (sample: `GVEC_Frenet_QH_NFP7_UNTWISTED_State_0000_00000000.dat` and `..._00000100.dat`), run `gvec_c --state-roundtrip in.dat out.dat`: parse via ReadState, write via WriteState from the parsed values with identical bases (no recompute of profiles/chi: copy `profiles_IP` as read, a_minor, r_major, vol as read). Pass criterion: `cmp in.dat out.dat` identical (all lines, header text, line ends `\n`). This tests the format layer only.
3. **Restart same resolution**: Fortran `gvec` with `restart` from file F gives a first state file; C does the same and the dofs after `change_base` (same base copy path) must be bit-equal to the file values, so rewriting at iteration 0 must give an identical file except profile lines (these are recomputed by the profile objects, within round-off) and a_minor/r_major/vol (EvalTotals, quadrature). Compare these three blocks with relative tolerance 1e-13 and the rest byte-identical (`compare.py` / `tools/selftest_compare.sh`).
4. **Restart different resolution** (fewer modes `mn_max`, other `nElems`/`deg`): compare C vs Fortran restarted dofs elementwise (tolerance 1e-12 relative to max-abs, since sbase interpolation uses LU solves). The mode-map step (Fourier part) must be exactly equal (copied values; compare with equality). Add cases: nfp mismatch (expect abort message), sin vs cos (abort), file missing (abort).
5. **CSV**: unit test header builder against the sample header (including trailing space), with all 8 combinations of accel/distance/axis; data-line test with fixed vector → byte compare with Fortran dump. Compare a whole run's `logMinimizer_*.csv` column-wise within tolerance (runtime column excluded).
6. **WriteDataToCSV**: golden test for header `"a" ,"b" ,"c"` and format E23.15/E15.5, including a `-0.0` input.
7. **netCDF**: write `visu_hmap_frenet.nc`-like test with `ncdump -h` comparison (dimension order, types, attributes, `NC_64BIT_OFFSET` = `ncdump -k` reports `64-bit offset`), then `ncdump` data diff vs the Fortran-produced sample, and load with `xarray` (python package reads). Check the vector-variable detection with names `X1X,X1Y,X1Z`.
8. **Python package**: load Fortran and C produced state files with the python package (`gvec.State`/run reading), compare evaluated fields.

## 7. Open questions

1. `sin_cos_map(i)` and constants (`_SIN_`, `_COS_`, `_SINCOS_`) are in fbase.F90, outside the scope; check numeric codes (sample has X1=2, X2=1, LA=1).
2. Mode ordering of `Xmn` (sin range / cos range, m-n loops) must be taken from fbase init; the state writer simply dumps `Xmn(:,iMode)`.
3. In `ReadState`, `chi_int, iota_int, phi_edge, ds` are declared default `REAL` (single precision), while `profiles_IP`, `s_GP`, `w_GP` are double. So the recomputed chi spline is accumulated with single precision intermediates (`phi_edge`, `ds`, `chi_int`, `iota_int` rounded to 32 bit) and then converted. The C port should reproduce that with `float` variables to be bit-identical, or use `double` and accept a ~1e-7 relative difference. Needs a decision. (`chi` is then used for restart profiles `eval_*_r`, not for the dofs.)
4. `SIGN(1.0e-99,Values)` uses a single-precision literal: in gfortran this constant underflows to 0 (with a warning). Confirm with the actual build flags (`-fno-range-check`?); if it were a real 1e-99 double, every value would be shifted by 1e-99, changing the zero values to `0.1E-98`-type entries (check sample CSVs from `WriteDataToCSV`, e.g. any `visu` csv, for a value that is exactly 0: in the log sample `0.769166580053577E-19` is not from this path).
5. `fBase_change_base`: if a new mode (m,n) is within the old `mn_max` but absent in the old base (e.g. old `exclude_mn_zero=true` and new includes (0,0)), `modeMap` is -1, so Fortran reads `old_data(:,-1)` (out of bounds, undefined without bounds checking). C should either zero it or abort; Fortran behavior is undefined, so no byte-identity target.
6. Runtime column weights `(/360000,6000,100,1/)` look inconsistent for milliseconds (should be 360000,6000,100,0.1 for hundredths). Replicate verbatim.
7. `WriteDataToCSV(append_in=.TRUE.)` writes a new header line again on each append (the only callers using append are in commented-out code in write_modes). Replicate as is.
8. Netcdf vector detection: in the vector case `attr_values(iVal,:)` is indexed after `iVal=iVal+vecdim-1`, so the last component's attributes are used. Replicate; the condition `INDEX(tmpVarNameY(:StrLen), stem//"Y")` is true if the Y name merely contains the stem plus Y within its first StrLen chars. Replicate with `strstr` on the truncated string.
9. Whether the Python reader needs `.dat` strictly (uses fixed strings in comment lines?) is assumed from the Fortran reader (skips the comments); I did not read the python package. Check `python/gvec` for any parsing of header comment lines.
10. `fileID` meaning (iteration number) and where `WriteState` is called from (`mhd3d_minimize`/`mhd3d.F90`) are outside this scope; ensure the C caller passes the same ID.
11. `restart_vars.F90` and `output_vtk.F90` were not read in detail (vtk is outside scope). `EvalTotals` (functionals) is required by the writer for `vol`, `surfAvg`.
12. MPI: the C port is assumed single-process; the `MPIroot` guards can be dropped.
