# Test cases

Reference cases for the tests in `tests/`. Each case has

- `input/`: `parameter.ini` and the netCDF file of the coordinate map, from the `test-CI/examples` folder of
  [GVEC](https://gitlab.mpcdf.mpg.de/gvec-group/gvec) v1.5.1 (MIT license, see `LICENSE-GVEC.txt` in the repository
  root). The only change is `hmap_nvisu = -1` (no visualisation output; the C port does not write it).
- `ref/`: output of the serial Fortran GVEC v1.5.1 build (state files, minimizer CSV, stdout).
- `omp8/`: the same run with 8 OpenMP threads, as a rounding baseline.

| Case | Coordinate map | Expected agreement of the C port |
|---|---|---|
| `axisNB_QH_nfp7` | 21 (axis + frame from netCDF) | bit-identical |
| `axisNB_N3_knot` | 21 | bit-identical |
| `axisNB_N2-12` | 21 | bit-identical |
| `frenet_QH_nfp7_untwisted` | 20 (Frenet frame) | states within 1e-12 (file `ROUNDING`) |
| `ellipstell_lowres`, `ellipstell_perturb_legacy`, `ellipstell_iota_pres_bspl`, `analytic_gs_elliptok` | 1 (torus, X1 = R, X2 = Z) | bit-identical |
| `w7x` | 1, varying pressure and iota polynomials, radial grid type 4 | bit-identical |

Regenerate with `tools/make_example_refs.sh` (needs a GVEC v1.5.1 checkout and its Fortran build).
