#ifndef GVEC_BSPLINE_H
#define GVEC_BSPLINE_H
/* Port of the parts of the Selalib-derived B-spline library used by GVEC v1.5.1 (src/base/bsplines):
 * non-uniform clamped B-splines (sll_t_bsplines_non_uniform), banded matrix (sll_t_spline_matrix_banded),
 * 1D spline interpolator with Greville boundary conditions (sll_t_spline_interpolator_1d).
 * All indices exposed by the API are 1-based like in Fortran. */

typedef struct {
  int degree, ncells, nbasis;
  double xmin, xmax;
  double *knots_mem; /* knots(1-degree : ncells+1+degree) */
  double *knots;     /* knots[i] valid for 1-degree <= i <= ncells+1+degree */
} gvec_bspl;

void gvec_bspl_init(gvec_bspl *b, int degree, int ncells, const double *breaks /* [ncells+1] */);
void gvec_bspl_free(gvec_bspl *b);
int gvec_bspl_find_cell(const gvec_bspl *b, double x);                    /* 1-based cell */
void gvec_bspl_eval_basis(const gvec_bspl *b, double x, double *values, int *jmin);   /* values[0..deg] */
void gvec_bspl_eval_deriv(const gvec_bspl *b, double x, double *derivs, int *jmin);   /* derivs[0..deg] */
/* derivs(0:n, 0:deg), column-major with leading dimension ld (>= n+1): derivs[k + ld*j] = (d/dx)^k B_{jmin+j} */
void gvec_bspl_eval_basis_and_n_derivs(const gvec_bspl *b, double x, int n, double *derivs, int ld, int *jmin);

typedef struct {
  int n, kl, ku, ldab;
  double *q;  /* (ldab, n) column-major, LAPACK band storage for DGBTRF */
  int *ipiv;
  int factorized;
} gvec_banded;

void gvec_banded_init(gvec_banded *m, int n, int kl, int ku);
void gvec_banded_free(gvec_banded *m);
void gvec_banded_reset(gvec_banded *m);
void gvec_banded_set(gvec_banded *m, int i, int j, double a);   /* 1-based */
void gvec_banded_add(gvec_banded *m, int i, int j, double a);
double gvec_banded_get(const gvec_banded *m, int i, int j);
void gvec_banded_factorize(gvec_banded *m);
void gvec_banded_solve(const gvec_banded *m, int nrhs, double *bx); /* bx (n, nrhs) in place */

typedef struct {
  const gvec_bspl *bspl;
  int odd;
  double dx;
  double *tau;     /* [nbasis] interpolation points (Greville) */
  int has_matrix;  /* 0 for degree 1 */
  gvec_banded matrix;
} gvec_interpol;

void gvec_interpol_init(gvec_interpol *I, const gvec_bspl *b);   /* greville BCs at both ends */
void gvec_interpol_free(gvec_interpol *I);
void gvec_interpol_compute(const gvec_interpol *I, const double *gtau, double *bcoef); /* both [nbasis] */

#endif
