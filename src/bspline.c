#include "bspline.h"
#include "gvec_util.h"
#include "linalg.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------- non-uniform B-splines */
void gvec_bspl_init(gvec_bspl *b, int degree, int ncells, const double *breaks) {
  b->degree = degree;
  b->ncells = ncells;
  b->nbasis = ncells + degree;
  int npoints = ncells + 1;
  b->knots_mem = gvec_malloc(sizeof(double) * (size_t)(npoints + 2 * degree));
  b->knots = b->knots_mem + (degree - 1); /* knots[1-degree] = knots_mem[0] */
  for (int i = 1; i <= npoints; i++) b->knots[i] = breaks[i - 1];
  for (int i = 1; i <= degree; i++) {
    b->knots[1 - i] = breaks[0];
    b->knots[npoints + i] = breaks[npoints - 1];
  }
  b->xmin = breaks[0];
  b->xmax = breaks[npoints - 1];
}

void gvec_bspl_free(gvec_bspl *b) { free(b->knots_mem); b->knots_mem = b->knots = NULL; }

int gvec_bspl_find_cell(const gvec_bspl *b, double x) {
  int npoints = b->ncells + 1;
  const double *k = b->knots;
  if (x > k[npoints]) return b->ncells;
  if (x < k[1]) return 1;
  if (x == k[1]) return 1;
  if (x == k[npoints]) return b->ncells;
  int low = 1, high = npoints, icell = (low + high) / 2;
  while (x < k[icell] || x >= k[icell + 1]) {
    if (x < k[icell]) high = icell; else low = icell;
    icell = (low + high) / 2;
  }
  return icell;
}

void gvec_bspl_eval_basis(const gvec_bspl *b, double x, double *values, int *jmin) {
  int icell = gvec_bspl_find_cell(b, x);
  int deg = b->degree;
  double left[64], right[64];
  const double *k = b->knots;
  *jmin = icell; /* offset = 0 (non-periodic) */
  values[0] = 1.0;
  for (int j = 1; j <= deg; j++) {
    left[j] = x - k[icell + 1 - j];
    right[j] = k[icell + j] - x;
    double saved = 0.0;
    for (int r = 0; r <= j - 1; r++) {
      double temp = values[r] / (right[r + 1] + left[j - r]);
      values[r] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    values[j] = saved;
  }
}

void gvec_bspl_eval_deriv(const gvec_bspl *b, double x, double *derivs, int *jmin) {
  int icell = gvec_bspl_find_cell(b, x);
  int deg = b->degree;
  double degree_real = (double)deg;
  double left[64], right[64];
  const double *k = b->knots;
  *jmin = icell;
  derivs[0] = 1.0;
  for (int j = 1; j <= deg - 1; j++) {
    left[j] = x - k[icell + 1 - j];
    right[j] = k[icell + j] - x;
    double saved = 0.0;
    for (int r = 0; r <= j - 1; r++) {
      double temp = derivs[r] / (right[r + 1] + left[j - r]);
      derivs[r] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    derivs[j] = saved;
  }
  double saved = degree_real * derivs[0] / (k[icell + 1] - k[icell + 1 - deg]);
  derivs[0] = -saved;
  for (int j = 1; j <= deg - 1; j++) {
    double temp = saved;
    saved = degree_real * derivs[j] / (k[icell + j + 1] - k[icell + j + 1 - deg]);
    derivs[j] = temp - saved;
  }
  derivs[deg] = saved;
}

void gvec_bspl_eval_basis_and_n_derivs(const gvec_bspl *b, double x, int n, double *derivs, int ld, int *jmin) {
  int icell = gvec_bspl_find_cell(b, x);
  int deg = b->degree;
  const double *kn = b->knots;
  double left[64], right[64];
  double ndu[64][64]; /* ndu[r][c] == Fortran ndu(r,c) */
  double a[2][64];
  *jmin = icell;
#define D(kk, jj) derivs[(kk) + (size_t)ld * (jj)]
  ndu[0][0] = 1.0;
  for (int j = 1; j <= deg; j++) {
    left[j] = x - kn[icell + 1 - j];
    right[j] = kn[icell + j] - x;
    double saved = 0.0;
    for (int r = 0; r <= j - 1; r++) {
      ndu[j][r] = 1.0 / (right[r + 1] + left[j - r]);
      double temp = ndu[r][j - 1] * ndu[j][r];
      ndu[r][j] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    ndu[j][j] = saved;
  }
  for (int j = 0; j <= deg; j++) D(0, j) = ndu[j][deg];
  for (int r = 0; r <= deg; r++) {
    int s1 = 0, s2 = 1;
    a[0][0] = 1.0;
    for (int k = 1; k <= n; k++) {
      double d = 0.0;
      int rk = r - k, pk = deg - k, j1, j2;
      /* As compiled by gfortran -O3 -march=native (disassembly of libGVEC.a, v1.5.1): the j loop runs scalar
       * (the vector version is excluded by the runtime alias check on the interleaved rows of a) and is NOT
       * fused (GCC avoids FMA chains in reductions), the last term IS fused (vfnmadd231sd). */
      if (r >= k) {
        a[s2][0] = a[s1][0] * ndu[pk + 1][rk];
        d = a[s2][0] * ndu[rk][pk];
      }
      j1 = (rk > -1) ? 1 : -rk;
      j2 = (r - 1 <= pk) ? k - 1 : deg - r;
      for (int j = j1; j <= j2; j++) {
        double t = (a[s1][j] - a[s1][j - 1]) * ndu[pk + 1][rk + j];
        a[s2][j] = t;
        double pr = t * ndu[rk + j][pk];
        GVEC_NOFUSE(pr);
        d = d + pr;
      }
      if (r <= pk) {
        double t = a[s1][k - 1] * ndu[pk + 1][r];
        GVEC_NOFUSE(t);
        a[s2][k] = -t;
        d = fma(-t, ndu[r][pk], d);
      }
      D(k, r) = d;
      int t = s1; s1 = s2; s2 = t;
    }
  }
  int r = deg;
  for (int k = 1; k <= n; k++) {
    for (int j = 0; j <= deg; j++) D(k, j) = D(k, j) * (double)r;
    r = r * (deg - k);
  }
#undef D
}

/* ---------------------------------------------------------------- banded matrix */
void gvec_banded_init(gvec_banded *m, int n, int kl, int ku) {
  m->n = n; m->kl = kl; m->ku = ku;
  m->ldab = 2 * kl + ku + 1;
  m->q = gvec_calloc((size_t)m->ldab * (size_t)n, sizeof(double));
  m->ipiv = gvec_calloc((size_t)n, sizeof(int));
  m->factorized = 0;
}
void gvec_banded_free(gvec_banded *m) { free(m->q); free(m->ipiv); m->q = NULL; m->ipiv = NULL; }
void gvec_banded_reset(gvec_banded *m) {
  memset(m->q, 0, sizeof(double) * (size_t)m->ldab * (size_t)m->n);
  memset(m->ipiv, 0, sizeof(int) * (size_t)m->n);
  m->factorized = 0;
}
#define QIDX(m, i, j) ((size_t)((m)->kl + (m)->ku + (i) - (j)) + (size_t)(m)->ldab * (size_t)((j) - 1))
void gvec_banded_set(gvec_banded *m, int i, int j, double a) { m->q[QIDX(m, i, j)] = a; }
void gvec_banded_add(gvec_banded *m, int i, int j, double a) { m->q[QIDX(m, i, j)] = m->q[QIDX(m, i, j)] + a; }
double gvec_banded_get(const gvec_banded *m, int i, int j) { return m->q[QIDX(m, i, j)]; }
void gvec_banded_factorize(gvec_banded *m) {
  int info;
  dgbtrf_(&m->n, &m->n, &m->kl, &m->ku, m->q, &m->ldab, m->ipiv, &info);
  if (info < 0) GVEC_ABORT(NULL, "DGBTRF: illegal value of argument %d", -info);
  if (info > 0) GVEC_ABORT(NULL, "DGBTRF: U(%d,%d) is exactly zero, matrix is singular", info, info);
  m->factorized = 1;
}
void gvec_banded_solve(const gvec_banded *m, int nrhs, double *bx) {
  int info;
  dgbtrs_("N", &m->n, &m->kl, &m->ku, &nrhs, m->q, &m->ldab, m->ipiv, bx, &m->n, &info, 1);
  if (info < 0) GVEC_ABORT(NULL, "DGBTRS: illegal value of argument %d", -info);
}

/* ---------------------------------------------------------------- interpolator (Greville, non-uniform) */
void gvec_interpol_init(gvec_interpol *I, const gvec_bspl *b) {
  memset(I, 0, sizeof *I);
  I->bspl = b;
  int deg = b->degree, ncells = b->ncells, nbasis = b->nbasis;
  I->odd = deg % 2;
  I->dx = (b->xmax - b->xmin) / ncells;
  /* interpolation points: temp_knots(2-degree:ntau), ntau = nbasis (no Hermite BCs) */
  int ntau = nbasis;
  double *tk_mem = gvec_malloc(sizeof(double) * (size_t)(ntau + deg - 1));
  double *tk = tk_mem - (2 - deg); /* tk[i], i = 2-deg..ntau */
  const double *breaks = b->knots + 1; /* breaks(1:ncells+1) -> breaks[0..ncells] */
  for (int i = 2 - deg; i <= 0; i++) tk[i] = breaks[0];
  for (int i = 1; i <= ncells + 1; i++) tk[i] = breaks[i - 1];
  for (int i = ncells + 2; i <= ntau; i++) tk[i] = breaks[ncells];
  double inv_deg = 1.0 / (double)deg;
  I->tau = gvec_malloc(sizeof(double) * (size_t)ntau);
  for (int i = 1; i <= ntau; i++) {
    double s = 0.0; /* SUM(temp_knots(i+1-degree:i)) */
    for (int k = i + 1 - deg; k <= i; k++) s += tk[k];
    I->tau[i - 1] = s * inv_deg;
  }
  if (I->odd == 1) { I->tau[0] = b->xmin; I->tau[ntau - 1] = b->xmax; }
  free(tk_mem);
  /* number of diagonals (s_compute_num_diags_non_uniform, non-periodic) */
  int kl = 0, ku = 0;
  for (int i = 1; i <= nbasis; i++) {
    int icell = gvec_bspl_find_cell(b, I->tau[i - 1]);
    for (int s = 1; s <= deg + 1; s++) {
      int j = icell - 1 + s, d = j - i;
      if (d > ku) ku = d;
      if (-d > kl) kl = -d;
    }
  }
  if (deg == 1) { I->has_matrix = 0; return; }
  I->has_matrix = 1;
  gvec_banded_init(&I->matrix, nbasis, kl, ku);
  double values[64];
  for (int i = 1; i <= nbasis; i++) {
    int jmin;
    gvec_bspl_eval_basis(b, I->tau[i - 1], values, &jmin);
    for (int s = 1; s <= deg + 1; s++) {
      int j = ((jmin + s - 2) % nbasis + nbasis) % nbasis + 1; /* modulo(jmin+s-2, nbasis)+1 */
      gvec_banded_set(&I->matrix, i, j, values[s - 1]);
    }
  }
  gvec_banded_factorize(&I->matrix);
}

void gvec_interpol_free(gvec_interpol *I) {
  free(I->tau);
  if (I->has_matrix) gvec_banded_free(&I->matrix);
}

void gvec_interpol_compute(const gvec_interpol *I, const double *gtau, double *bcoef) {
  int nbasis = I->bspl->nbasis;
  memcpy(bcoef, gtau, sizeof(double) * (size_t)nbasis);
  if (!I->has_matrix) return; /* degree 1 */
  gvec_banded_solve(&I->matrix, 1, bcoef);
}
