# Design notes

Working notes written while porting, one per Fortran module or topic: inputs, outputs, formulas, loop orders,
rounding details and open questions at the time of writing. They describe the Fortran code; where the C code
differs, `docs/HISTORY.md` and the comments in `src/` are authoritative.

- Fortran paths are given as `upstream/src/...` (and Python paths as `upstream/python/...`), relative to the GVEC
  source tree named in `UPSTREAM.md`. Line numbers refer to that version.
- `PORT_PLAN.md` is the development log of the port; its content is condensed in `docs/HISTORY.md`. Section numbers
  cited from it are not kept.
- "The project" means the original use case of the port: pygvec runs with coordinate map 21 (axis and frame from a
  netCDF file), B-spline degree 5, Fourier resolution up to M6 N16.
- `lr_init`, `lr_fixiota` (low resolution, M3 N8, 2 elements) and `hr_init`, `hr_bspl10`, `hr_conv`, `hr_fix300`
  (high resolution, M6 N16, 5 elements) are the development reference cases of the port, all with coordinate map 21.
  They are built from a private geometry and are not included; `testcases/` has public GVEC examples instead.
