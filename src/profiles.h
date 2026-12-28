#ifndef GVEC_PROFILES_H
#define GVEC_PROFILES_H
/* Port of the radial profiles of GVEC v1.5.1 (src/profiles: c_rprofile, rprofile_polynomial, rprofile_bspline),
 * the cubic spline interpolation (src/base/cubic_spline.F90: interpolate_cubic_spline) and InitProfile
 * (src/functionals/mhd3d/mhd3d.F90). Profiles are functions of rho2 = rho^2 = Phi/Phi_edge.
 * See docs/design_lambda_solvar_profiles.md. */
#include "bspline.h"

enum { GVEC_PROF_POLY = 1, GVEC_PROF_BSPL = 2 };

typedef struct {
  int type;
  int n_coefs;
  double *coefs;      /* [n_coefs], polynomial: ascending powers of rho2 */
  int deg;
  /* bspline only */
  int n_knots;
  double *knots;      /* [n_knots], including the repeated edge knots */
  int has_bspl;       /* deg > 0 */
  gvec_bspl bspl;
} gvec_profile;

void gvec_profile_poly_init(gvec_profile *p, int n_coefs, const double *coefs);
void gvec_profile_bspl_init(gvec_profile *p, int n_knots, const double *knots, int n_coefs, const double *coefs);
void gvec_profile_free(gvec_profile *p);
void gvec_profile_copy(gvec_profile *dst, const gvec_profile *src);

/* deriv-th derivative with respect to rho2 (any deriv >= 0) */
double gvec_profile_eval_at_rho2(const gvec_profile *p, double rho2, int deriv);
/* deriv-th derivative with respect to rho, deriv in [0,4] */
double gvec_profile_eval_at_rho(const gvec_profile *p, double rho, int deriv);
/* exact antiderivative with respect to rho2 (same type), *out is initialised */
void gvec_profile_antiderivative(const gvec_profile *p, gvec_profile *out);

/* interpolate_cubic_spline: BC 0 not-a-knot, 1 first derivative, 2 second derivative (value BC_val, NULL -> 0).
 * Returns malloc'd coefs [*ncoefs] and knots [*nknots]. */
void gvec_interpolate_cubic_spline(int n, const double *x, const double *f, const int BC[2], const double *BC_val,
                                   int *ncoefs, double **coefs, int *nknots, double **knots);

/* InitProfile: read <var>_type, <var>_coefs, ... from the parameter file (readin must be filled) */
void gvec_profile_from_params(gvec_profile *p, const char *var);

#endif
