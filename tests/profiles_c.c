/* Mirror of profiles_f.f90: reads the inputs dumped by the Fortran driver from <fdir>, writes the same dumps to <cdir>.
 * usage: profiles_c <fdir> <cdir> */
#include "cdump.h"
#include "profiles.h"

#define NPTS 60
static const char *C;
static double *rho, *rho2;

/* read a 1-D input dump and write it back unchanged, so that the comparison covers every file */
static double *rd(const char *F, const char *name, long *n) {
  double *a = cdump_read(F, name, n);
  cdump_r(C, name, a, 1, *n, 0, 0, 0);
  return a;
}
#define cdump_read(F, name, n) rd(F, name, n)

static void eval_one(const char *pre, const gvec_profile *p) {
  static double y2[NPTS * 8], y[NPTS * 5];
  char nm[128];
  for (int d = 0; d <= 7; d++)
    for (int i = 0; i < NPTS; i++) y2[i + NPTS * d] = gvec_profile_eval_at_rho2(p, rho2[i], d);
  for (int d = 0; d <= 4; d++)
    for (int i = 0; i < NPTS; i++) y[i + NPTS * d] = gvec_profile_eval_at_rho(p, rho[i], d);
  snprintf(nm, sizeof nm, "%srho2", pre); cdump_r(C, nm, y2, 2, NPTS, 8, 0, 0);
  snprintf(nm, sizeof nm, "%srho", pre);  cdump_r(C, nm, y, 2, NPTS, 5, 0, 0);
}

static void eval_all(const char *pre, const gvec_profile *p) {
  char nm[128];
  gvec_profile anti;
  snprintf(nm, sizeof nm, "%se_", pre); eval_one(nm, p);
  gvec_profile_antiderivative(p, &anti);
  snprintf(nm, sizeof nm, "%sa_coefs", pre); cdump_r(C, nm, anti.coefs, 1, anti.n_coefs, 0, 0, 0);
  if (anti.type == GVEC_PROF_BSPL) { snprintf(nm, sizeof nm, "%sa_knots", pre); cdump_r(C, nm, anti.knots, 1, anti.n_knots, 0, 0, 0); }
  snprintf(nm, sizeof nm, "%sa_", pre); eval_one(nm, &anti);
  gvec_profile_free(&anti);
}

int main(int argc, char **argv) {
  if (argc != 3) { fprintf(stderr, "usage: profiles_c fdir cdir\n"); return 1; }
  const char *F = argv[1];
  C = argv[2];
  long n, nk;
  char pre[32], nm[128];
  rho = cdump_read(F, "in_rho", &n);
  rho2 = cdump_read(F, "in_rho2", &n);
  for (int ic = 1; ic <= 5; ic++) {
    snprintf(pre, sizeof pre, "p%d_", ic);
    snprintf(nm, sizeof nm, "%sin_coefs", pre);
    double *c = cdump_read(F, nm, &n);
    gvec_profile p;
    gvec_profile_poly_init(&p, (int)n, c);
    eval_all(pre, &p);
    gvec_profile_free(&p); free(c);
  }
  for (int ic = 1; ic <= 5; ic++) {
    snprintf(pre, sizeof pre, "b%d_", ic);
    snprintf(nm, sizeof nm, "%sin_coefs", pre);
    double *c = cdump_read(F, nm, &n);
    snprintf(nm, sizeof nm, "%sin_knots", pre);
    double *k = cdump_read(F, nm, &nk);
    gvec_profile p;
    gvec_profile_bspl_init(&p, (int)nk, k, (int)n, c);
    eval_all(pre, &p);
    gvec_profile_free(&p); free(c); free(k);
  }
  const int bc[7][2] = {{0, 0}, {1, 0}, {0, 2}, {1, 2}, {2, 1}, {1, 1}, {0, 0}};
  for (int ic = 1; ic <= 7; ic++) {
    snprintf(pre, sizeof pre, "s%d_", ic);
    snprintf(nm, sizeof nm, "%sin_x", pre); double *x = cdump_read(F, nm, &n);
    snprintf(nm, sizeof nm, "%sin_f", pre); double *f = cdump_read(F, nm, &n);
    snprintf(nm, sizeof nm, "%sin_bcv", pre); double *bcv = cdump_read(F, nm, &nk);
    int nc, nkn;
    double *coefs, *knots;
    gvec_interpolate_cubic_spline((int)n, x, f, bc[ic - 1], ic == 6 ? NULL : bcv, &nc, &coefs, &nkn, &knots);
    snprintf(nm, sizeof nm, "%scoefs", pre); cdump_r(C, nm, coefs, 1, nc, 0, 0, 0);
    snprintf(nm, sizeof nm, "%sknots", pre); cdump_r(C, nm, knots, 1, nkn, 0, 0, 0);
    gvec_profile p;
    gvec_profile_bspl_init(&p, nkn, knots, nc, coefs);
    eval_all(pre, &p);
    gvec_profile_free(&p); free(coefs); free(knots); free(x); free(f); free(bcv);
  }
  return 0;
}
