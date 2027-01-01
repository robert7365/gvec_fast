# Design note: coordinate map `hmap_RZ` (id 1)

Fortran source: `src/hmap/hmap_RZ.F90` (GVEC v1.5.1), base class defaults in `src/hmap/c_hmap.F90`. C code: section
"id 1: hmap_RZ" of `src/hmap.c`, dispatch branches in every `gvec_hmap_*` routine.

## The map

`q = (X1, X2, zeta) = (R, Z, zeta)` with `zeta` the toroidal angle, and

```
x = ( R cos(zeta), -R sin(zeta), Z )          metric G = diag(1, 1, R^2)          Jh = R
```

The map has no parameters (nothing is read from the parameter file) and no data: `nfp` keeps the `c_hmap` default
`-1` (so `InitMHD3D` reads `nfp` from the parameter file) and `n_max` the default `0` (no extra zeta resolution for
the map). The used boundary and axis come from the parameter file (`X1_b_cos(m;n)` and so on) or from a boundary file,
as for every map.

## Structure in C

| Function | Fortran | Note |
|---|---|---|
| `RZ_init` | `hmap_RZ_init` | prints the two banner lines of the Fortran code (4 blanks indent) |
| `RZ_init_aux` | `hmap_RZ_init_aux` | only `zeta` and `do_2nd_der` are stored |
| `RZ_eval_all_e` | `hmap_RZ_eval_all_e` | the per-point kernel of `eval_all`: the only hot path; `Gh11 = Gh22 = 1`, `Jh = R`, `g_zz = dX1_dz*dX1_dz + dX2_dz*dX2_dz + R*R`, `g_zz_dq1 = 2R`, all other derivatives 0 |
| `RZ_eval`, `RZ_eval_dxdq`, `RZ_get_dx_dqi`, `RZ_get_ddx_dqij` | same names | trivial trigonometric expressions |
| `RZ_eval_gij`, `RZ_eval_gij_dq` | `hmap_RZ_eval_gij(_dq)` | `SUM(qL * (/qR1, qR2, R**2*qR3/))`, and `qL3*2*R*qR3*q_vec1` |
| `_aux` variants | inherited `hmap_eval_*_aux` of `c_hmap` | call the pointwise routine with `(q1, q2, xv%zeta)` |

`hmap_RZ_test` (`testlevel > 0`) is not ported (the C port aborts for `testlevel > 0` in general).

## Floating-point details (why the results are bit-identical)

Found with `objdump` of `hmap_RZ.F90.o` in the serial reference build (`tools/asm_routine.sh`):

- `eval_dxdq`: gfortran vectorises the first two components together. `q_vec(3)*q_in(1)` and both products with
  `q_vec(1)` are rounded and the product with `q_vec(3)*q_in(1)` is fused into the difference (`vfnmadd231pd`):
  `out1 = fma(-sin, qv3*R, qv1*cos)`, `out2 = fma(-cos, qv3*R, -(qv1*sin))`. The natural C expression fuses the other
  product and differs in the last bit.
- `eval_gij`: the products of components 1 and 2 are rounded and added in order, the third is fused (`dot3v`).
- `eval_gij_dq`: plain multiplications in the order of the Fortran expression.
- `sincos` is used for the pair `sin(zeta), cos(zeta)`; glibc's `sincos` agrees with `sin` and `cos` bit for bit.

## Verification

- `tests/run_hmap_test.sh` (all 22 dumps of map 1 bit-identical, including `eval_all` for the three `dim_zeta`
  choices, auxiliary variables and every pointwise routine with and without auxiliary data).
- End to end on the GVEC examples that use map 1 (`analytic_gs_elliptok`, `ellipstell_*`, `tilted_elliptok_hmap_RZ`,
  `w7x`): all state files and minimizer logs identical to the serial Fortran build (`tools/compare_examples.sh`);
  five of them are in `testcases/`.
- pygvec: 257 evaluated arrays per state bit-identical (well depth, Mercier terms, I_tor, B, J, PEST), the Boozer
  transform bit-identical, and a full `gvec.run` of the `w7x` example with the zero-current Picard iteration gives
  identical state files on both backends.

## Not ported

Map 3 (`hmap_cyl`) and 10 (`hmap_knot`) still abort with `NotImplementedError`. VMEC initial equilibria
(`whichInitEquilibrium = 1`, used by the `vmec_*` and `w7x_from_vmec_*` examples, which use map 1) are not ported.
