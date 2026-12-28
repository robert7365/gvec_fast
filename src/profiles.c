/* Port of the GVEC v1.5.1 radial profiles, see profiles.h.
 * The arithmetic follows the Fortran expressions term by term (same operand order, so that FMA contraction
 * gives the same results with -ffp-contract=fast). */
#include "profiles.h"
#include "gvec_util.h"
#include "readin.h"
#include "vecmath.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------- helpers (c_rprofile.F90, globals.F90) */
static double poly_derivative_prefactor(int D, int deriv) {
  double prefactor = 1.0;
  for (int i = D - deriv + 1; i <= D; i++) prefactor = prefactor * (double)i;
  return prefactor;
}

/* rho**k for k = 0,1,2 (gfortran expands real**integer into multiplications) */
static inline double ipow(double x, int k) {
  double r = 1.0;
  if (k == 1) r = x;
  else if (k == 2) r = x * x;
  return r;
}

static inline double rho2_derivative(double rho, int deriv) {
  if (deriv > 2) return 0.0;
  return poly_derivative_prefactor(2, deriv) * ipow(rho, 2 - deriv);
}

static double eval1dpoly(int n, const double *c, double x) {
  double y = 0.0;
  for (int i = n; i >= 1; i--) y = y * x + c[i - 1];
  return y;
}

static double eval1dpoly_deriv(int n, const double *c, double x) {
  double y = 0.0;
  for (int i = n; i >= 2; i--) y = y * x + (double)(i - 1) * c[i - 1];
  return y;
}

/* ---------------------------------------------------------------- constructors */
void gvec_profile_poly_init(gvec_profile *p, int n_coefs, const double *coefs) {
  memset(p, 0, sizeof *p);
  p->type = GVEC_PROF_POLY;
  p->n_coefs = n_coefs;
  p->deg = n_coefs - 1;
  p->coefs = gvec_malloc(sizeof(double) * (size_t)(n_coefs > 0 ? n_coefs : 1));
  if (n_coefs > 0) memcpy(p->coefs, coefs, sizeof(double) * (size_t)n_coefs);
}

void gvec_profile_bspl_init(gvec_profile *p, int n_knots, const double *knots, int n_coefs, const double *coefs) {
  memset(p, 0, sizeof *p);
  p->type = GVEC_PROF_BSPL;
  /* multiplicity of the first knot determines the degree */
  int cnt0 = 0, cnt1 = 0;
  for (int i = 0; i < n_knots; i++) {
    if (fabs(knots[i] - knots[0]) <= 1e-12) cnt0++;
    if (fabs(knots[i] - knots[n_knots - 1]) <= 1e-12) cnt1++;
  }
  p->deg = cnt0 - 1;
  if (cnt1 != p->deg + 1)
    GVEC_ABORT(NULL, "The Bspline knot sequence need the same multiplicity at the beginning and end (=degree+1).");
  if (n_coefs != n_knots - p->deg - 1) GVEC_ABORT(NULL, "Number of Bspline coeffcients must be number of knots - (degree+1)!");
  p->n_knots = n_knots;
  p->n_coefs = n_coefs;
  p->knots = gvec_malloc(sizeof(double) * (size_t)n_knots);
  p->coefs = gvec_malloc(sizeof(double) * (size_t)(n_coefs > 0 ? n_coefs : 1));
  memcpy(p->knots, knots, sizeof(double) * (size_t)n_knots);
  if (n_coefs > 0) memcpy(p->coefs, coefs, sizeof(double) * (size_t)n_coefs);
  if (p->deg > 0) {
    /* breaks = knots(deg+1 : n_knots-deg), the repeated edge knots removed */
    int nbreaks = n_knots - 2 * p->deg;
    gvec_bspl_init(&p->bspl, p->deg, nbreaks - 1, p->knots + p->deg);
    p->has_bspl = 1;
  }
}

void gvec_profile_free(gvec_profile *p) {
  if (p->has_bspl) gvec_bspl_free(&p->bspl);
  free(p->coefs);
  free(p->knots);
  memset(p, 0, sizeof *p);
}

void gvec_profile_copy(gvec_profile *dst, const gvec_profile *src) {
  if (src->type == GVEC_PROF_POLY) gvec_profile_poly_init(dst, src->n_coefs, src->coefs);
  else if (src->type == GVEC_PROF_BSPL) gvec_profile_bspl_init(dst, src->n_knots, src->knots, src->n_coefs, src->coefs);
  else memset(dst, 0, sizeof *dst);
}

/* ---------------------------------------------------------------- evaluation */
static double poly_eval_at_rho2(const gvec_profile *p, double rho2, int deriv) {
  if (deriv > p->deg) return 0.0;
  if (deriv == 0) return eval1dpoly(p->n_coefs, p->coefs, rho2);
  if (deriv == 1) return eval1dpoly_deriv(p->n_coefs, p->coefs, rho2);
  double v = 0.0;
  for (int d = p->deg + 1; d >= deriv + 1; d--) {
    double prefactor = poly_derivative_prefactor(d - 1, deriv);
    v = v * rho2 + prefactor * p->coefs[d - 1];
  }
  return v;
}

static double bspl_eval_at_rho2(const gvec_profile *p, double rho2, int deriv) {
  if (deriv > p->deg) return 0.0;
  /* deg == 0: the Fortran B-spline object is not allocated and evaluating is undefined */
  if (!p->has_bspl) GVEC_ABORT(NULL, "bspline profile of degree 0 cannot be evaluated");
  int deg = p->deg, ld = deriv + 1, jmin;
  double base[64 * 64];
  if (deg > 60) GVEC_ABORT(NULL, "bspline profile degree too large");
  gvec_bspl_eval_basis_and_n_derivs(&p->bspl, rho2, deriv, base, ld, &jmin);
  /* SUM(coefs(j0:j0+deg)*base_eval(deriv,:)): gfortran's vectorized in-order reduction */
  return gvec_fdot(deg + 1, p->coefs + (jmin - 1), 1, base + deriv, ld);
}

double gvec_profile_eval_at_rho2(const gvec_profile *p, double rho2, int deriv) {
  if (p->type == GVEC_PROF_POLY) return poly_eval_at_rho2(p, rho2, deriv);
  if (p->type == GVEC_PROF_BSPL) return bspl_eval_at_rho2(p, rho2, deriv);
  GVEC_ABORT(NULL, "profile not initialized");
}

/* Chain rule for rho derivatives. The fused multiply-adds are written out explicitly as gfortran contracts them
 * in c_rprofile.F90 (checked in the disassembly of libGVEC.a, v1.5.1, -O3 -march=native):
 *   drho2 = fma(g1^2, f2, g2*f1)
 *   drho3 = fma(f1, g3, fma(3*g1*f2, g2, g1^3*f3))
 *   drho4 = fma(f1, g4, fma(4*f2*g3, g1, fma(3*f2, g2^2, fma(f4, g1^4, 6*f3*g2*g1^2)))) */
static double drho2(const gvec_profile *p, double rho) {
  double rho2 = rho2_derivative(rho, 0);
  double g1 = rho2_derivative(rho, 1), g2 = rho2_derivative(rho, 2);
  double f2 = gvec_profile_eval_at_rho2(p, rho2, 2), f1 = gvec_profile_eval_at_rho2(p, rho2, 1);
  double g1sq = g1 * g1, t = g2 * f1;
  GVEC_NOFUSE(g1sq); GVEC_NOFUSE(t);
  return fma(g1sq, f2, t);
}

static double drho3(const gvec_profile *p, double rho) {
  double rho2 = rho2_derivative(rho, 0);
  double g1 = rho2_derivative(rho, 1), g2 = rho2_derivative(rho, 2), g3 = rho2_derivative(rho, 3);
  double f1 = gvec_profile_eval_at_rho2(p, rho2, 1), f2 = gvec_profile_eval_at_rho2(p, rho2, 2);
  double f3 = gvec_profile_eval_at_rho2(p, rho2, 3);
  double t1 = 3.0 * g1 * f2, g1c = g1 * g1 * g1;
  GVEC_NOFUSE(t1); GVEC_NOFUSE(g1c);
  double t2 = g1c * f3;
  GVEC_NOFUSE(t2);
  return fma(f1, g3, fma(t1, g2, t2));
}

static double drho4(const gvec_profile *p, double rho) {
  double rho2 = rho2_derivative(rho, 0);
  double g1 = rho2_derivative(rho, 1), g2 = rho2_derivative(rho, 2), g3 = rho2_derivative(rho, 3);
  double g4 = rho2_derivative(rho, 4);
  double f1 = gvec_profile_eval_at_rho2(p, rho2, 1), f2 = gvec_profile_eval_at_rho2(p, rho2, 2);
  double f3 = gvec_profile_eval_at_rho2(p, rho2, 3), f4 = gvec_profile_eval_at_rho2(p, rho2, 4);
  double g1sq = g1 * g1, g2sq = g2 * g2;
  GVEC_NOFUSE(g1sq); GVEC_NOFUSE(g2sq);
  double g1q = g1sq * g1sq;
  double t6 = 6.0 * f3 * g2 * g1sq, t3 = 3.0 * f2, t4 = 4.0 * f2 * g3;
  GVEC_NOFUSE(g1q); GVEC_NOFUSE(t6); GVEC_NOFUSE(t3); GVEC_NOFUSE(t4);
  double s = fma(f4, g1q, t6);
  s = fma(t3, g2sq, s);
  s = fma(t4, g1, s);
  return fma(f1, g4, s);
}

double gvec_profile_eval_at_rho(const gvec_profile *p, double rho, int deriv) {
  double rho2 = rho2_derivative(rho, 0);
  switch (deriv) {
  case 0: return gvec_profile_eval_at_rho2(p, rho2, 0);
  case 1: return gvec_profile_eval_at_rho2(p, rho2, 1) * rho2_derivative(rho, 1);
  case 2: return drho2(p, rho);
  case 3: return drho3(p, rho);
  case 4: return drho4(p, rho);
  default:
    GVEC_ABORT(NULL, "error in rprofile: derivatives higher than 4 with respect to rho=sqrt(phi/phi_edge) are not implemented!");
  }
}

/* ---------------------------------------------------------------- antiderivative */
void gvec_profile_antiderivative(const gvec_profile *p, gvec_profile *out) {
  int nc = p->n_coefs + 1;
  double *coefs = gvec_calloc((size_t)nc, sizeof(double));
  if (p->type == GVEC_PROF_POLY) {
    for (int i = 1; i <= p->n_coefs; i++) coefs[i] = p->coefs[i - 1] / (double)i;
    gvec_profile_poly_init(out, nc, coefs);
  } else if (p->type == GVEC_PROF_BSPL) {
    int nk = p->n_knots + 2, deg = p->deg + 1;
    double *knots = gvec_malloc(sizeof(double) * (size_t)nk);
    for (int i = 0; i < p->n_knots; i++) knots[i + 1] = p->knots[i];
    knots[0] = p->knots[0];
    knots[nk - 1] = p->knots[p->n_knots - 1];
    for (int i = 1; i <= p->n_coefs; i++) {
      double intermid = p->coefs[i - 1] * (p->knots[i + deg - 1] - p->knots[i - 1]) / (double)deg;
      coefs[i] = coefs[i - 1] + intermid;
    }
    gvec_profile_bspl_init(out, nk, knots, nc, coefs);
    free(knots);
  } else {
    GVEC_ABORT(NULL, "profile not initialized");
  }
  free(coefs);
}

/* ---------------------------------------------------------------- cubic spline interpolation */
void gvec_interpolate_cubic_spline(int n, const double *x, const double *f, const int BC[2], const double *BC_val,
                                   int *ncoefs_out, double **coefs_out, int *nknots_out, double **knots_out) {
  enum { deg = 3 };
  int innerpts[2] = {2, n - 1}, nbreaks = n, ncoefs = n, nbc_left = 0, nbc_right = 0;
  switch (BC[0]) {
  case 0: nbreaks--; innerpts[0] = 3; nbc_left = 0; break;
  case 1: case 2: ncoefs++; nbc_left = 1; break;
  default: GVEC_ABORT(NULL, "BC_left not implemented");
  }
  switch (BC[1]) {
  case 0: nbreaks--; innerpts[1] = n - 2; nbc_right = 0; break;
  case 1: case 2: ncoefs++; nbc_right = 1; break;
  default: GVEC_ABORT(NULL, "BC_right not implemented");
  }
  (void)nbc_right;
  if (n + nbc_left + nbc_right < 4) GVEC_ABORT(NULL, "minimum number of conditions of a cubic spline is 4");
  int nknots = nbreaks + 2 * deg;
  double *coefs = gvec_malloc(sizeof(double) * (size_t)ncoefs);
  double *knots = gvec_malloc(sizeof(double) * (size_t)nknots);
#define K(i) knots[(i) - 1]
  for (int i = 1; i <= nknots; i++) K(i) = -42e5;
  for (int i = 1; i <= 1 + deg; i++) K(i) = x[0];
  for (int i = nbreaks + deg; i <= nbreaks + 2 * deg; i++) K(i) = x[n - 1];
  if (innerpts[1] - innerpts[0] + 1 > 0)
    for (int i = 2 + deg, j = innerpts[0]; i <= nbreaks + deg - 1; i++, j++) K(i) = x[j - 1];
  gvec_bspl bspl;
  gvec_bspl_init(&bspl, deg, nbreaks - 1, &K(1 + deg));
#undef K
  if (bspl.nbasis != ncoefs) GVEC_ABORT(NULL, "problem with bspl basis in cubic spline");
  gvec_banded M;
  gvec_banded_init(&M, ncoefs, deg, deg);
  double base[deg + 1], dv[(deg + 1) * (deg + 1)];
  int jmin;
  for (int i = 1; i <= n; i++) {
    gvec_bspl_eval_basis(&bspl, x[i - 1], base, &jmin);
    coefs[i + nbc_left - 1] = f[i - 1];
    for (int s = 0; s <= deg; s++) gvec_banded_set(&M, i + nbc_left, jmin + s, base[s]);
  }
  if (BC[0] > 0) {
    int ld = BC[0] + 1;
    gvec_bspl_eval_basis_and_n_derivs(&bspl, x[0], BC[0], dv, ld, &jmin);
    for (int s = 0; s <= deg; s++) gvec_banded_set(&M, 1, jmin + s, dv[BC[0] + ld * s]);
    coefs[0] = BC_val ? BC_val[0] : 0.0;
  }
  if (BC[1] > 0) {
    int ld = BC[1] + 1;
    gvec_bspl_eval_basis_and_n_derivs(&bspl, x[n - 1], BC[1], dv, ld, &jmin);
    for (int s = 0; s <= deg; s++) gvec_banded_set(&M, ncoefs, jmin + s, dv[BC[1] + ld * s]);
    coefs[ncoefs - 1] = BC_val ? BC_val[1] : 0.0;
  }
  gvec_banded_factorize(&M);
  gvec_banded_solve(&M, 1, coefs);
  gvec_banded_free(&M);
  gvec_bspl_free(&bspl);
  *ncoefs_out = ncoefs; *coefs_out = coefs;
  *nknots_out = nknots; *knots_out = knots;
}

/* ---------------------------------------------------------------- InitProfile (mhd3d.F90) */
/* Fortran CHARACTER(LEN=len) assignment (truncate) followed by TRIM */
static void fstr_fit(char *dst, const char *src, int len) {
  int n = (int)strlen(src);
  if (n > len) n = len;
  memcpy(dst, src, (size_t)n);
  dst[n] = '\0';
  while (n > 0 && dst[n - 1] == ' ') dst[--n] = '\0';
}

void gvec_profile_from_params(gvec_profile *p, const char *var) {
  char key[64], region[64], ptype[21], bct[2][11];
  const char *possible[3] = {"not_a_knot", "1st_deriv", "2nd_deriv"};
  snprintf(region, sizeof region, "get-profile-%s", var);
  gvec_enter_subregion(region);
  double one = 1.0;
  snprintf(key, sizeof key, "%s_scale", var);
  double scale = readin_getreal(key, &one, 0);
  snprintf(key, sizeof key, "%s_type", var);
  char *s = readin_getstr(key, NULL);
  fstr_fit(ptype, s, 20);
  free(s);
  int nc = 0, nk = 0;
  double *coefs = NULL, *knots = NULL;
  if (!strcmp(ptype, "polynomial")) {
    snprintf(key, sizeof key, "%s_coefs", var);
    coefs = readin_getrealalloc(key, &nc, NULL, 0, 0);
    for (int i = 0; i < nc; i++) coefs[i] = coefs[i] * scale;
    gvec_profile_poly_init(p, nc, coefs);
  } else if (!strcmp(ptype, "bspline")) {
    snprintf(key, sizeof key, "%s_coefs", var);
    coefs = readin_getrealalloc(key, &nc, NULL, 0, 0);
    for (int i = 0; i < nc; i++) coefs[i] = coefs[i] * scale;
    snprintf(key, sizeof key, "%s_knots", var);
    knots = readin_getrealalloc(key, &nk, NULL, 0, 0);
    if (fabs(knots[0]) > 1.0e-12)
      GVEC_ABORT("InvalidParameterError", "First knot position must be =0 for bspline of %s profile!", var);
    if (fabs(knots[nk - 1] - 1.0) > 1.0e-12)
      GVEC_ABORT("InvalidParameterError", "Last knot position must be =1 for bspline of %s profile!", var);
    gvec_profile_bspl_init(p, nk, knots, nc, coefs);
  } else if (!strcmp(ptype, "interpolation")) {
    int nv = 0, nr = 0;
    snprintf(key, sizeof key, "%s_vals", var);
    double *vals = readin_getrealalloc(key, &nv, NULL, 0, 0);
    snprintf(key, sizeof key, "%s_rho2", var);
    double *rho2 = readin_getrealalloc(key, &nr, NULL, 0, 0);
    if (fabs(rho2[0]) > 1.0e-12)
      GVEC_ABORT("InvalidParameterError", "First rho2 position must be =0 for interpolation of %s profile!", var);
    if (fabs(rho2[nr - 1] - 1.0) > 1.0e-12)
      GVEC_ABORT("InvalidParameterError", "Last rho2 position must be =1 for interpolation of %s profile!", var);
    if (nv != nr) GVEC_ABORT("InvalidParameterError", "Size of %s_rho2 and %s_vals must be equal!", var, var);
    snprintf(key, sizeof key, "%s_BC_type_axis", var);
    s = readin_getstr(key, "not_a_knot"); fstr_fit(bct[0], s, 10); free(s);
    snprintf(key, sizeof key, "%s_BC_type_edge", var);
    s = readin_getstr(key, "not_a_knot"); fstr_fit(bct[1], s, 10); free(s);
    int BC[2] = {-1, -1};
    for (int ib = 0; ib < 2; ib++)
      for (int jb = 0; jb <= 2; jb++)
        if (bct[ib][0] && strstr(bct[ib], possible[jb])) { BC[ib] = jb; break; }
    if (BC[0] < 0 || BC[1] < 0)
      GVEC_ABORT("InvalidParameterError",
                 "BC_type of profile must be 'not_a_knot', '1st_deriv' or '2nd_deriv' ... got '%s' on axis and '%s' on edge",
                 bct[0], bct[1]);
    if (BC[0] > 0 || BC[1] > 0) {
      double bcv[2], bcp[2] = {0.0, 0.0};
      snprintf(key, sizeof key, "%s_BC_vals", var);
      readin_getrealarray(key, 2, bcp, 2, 0, bcv);
      gvec_interpolate_cubic_spline(nr, rho2, vals, BC, bcv, &nc, &coefs, &nk, &knots);
    } else {
      gvec_interpolate_cubic_spline(nr, rho2, vals, BC, NULL, &nc, &coefs, &nk, &knots);
    }
    for (int i = 0; i < nc; i++) coefs[i] = coefs[i] * scale;
    gvec_profile_bspl_init(p, nk, knots, nc, coefs);
    free(vals);
    free(rho2);
  } else {
    GVEC_ABORT("InvalidParameterError",
               "Specified %s_type unknown. Expecting 'polynomial', 'bspline' or 'interpolation' ... got '%s'", var, ptype);
  }
  free(knots);
  free(coefs);
  gvec_exit_subregion(region);
}
