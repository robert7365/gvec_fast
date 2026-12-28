#include "bff.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "ncfile.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

const char *gvec_sin_cos_map(int sin_cos) {
  static const char *m[3] = {"_sin_   ", "_cos_   ", "_sincos_"};
  if (sin_cos < 1 || sin_cos > 3) GVEC_ABORT(NULL, "sin_cos_map: invalid index %d", sin_cos);
  return m[sin_cos - 1];
}

void gvec_bff_new(gvec_bff *b, const char *filename) {
  memset(b, 0, sizeof *b);
  fprintf(gvec_out, "   READ BOUNDARY FROM NETCDF FILE \"%s\" ...\n", filename);
  snprintf(b->ncfile, sizeof b->ncfile, "%s", filename);
  gvec_ncfile nc;
  gvec_nc_open(&nc, b->ncfile);
  b->nfp = gvec_nc_get_int(&nc, "NFP");
  b->lasym = gvec_nc_get_int(&nc, "boundary/lasym");
  b->ntheta = gvec_nc_get_int(&nc, "boundary/ntheta");
  b->nzeta = gvec_nc_get_int(&nc, "boundary/nzeta");
  char i8[16], i4a[8], i4b[8];
  if (gvec_nc_var_exists(&nc, "boundary/m_max")) {
    b->m_max = gvec_nc_get_int(&nc, "boundary/m_max");
    if ((b->ntheta - 1) / 2 < b->m_max) b->m_max = (b->ntheta - 1) / 2;
  } else {
    b->m_max = (b->ntheta - 1) / 2;
    fprintf(gvec_out, "      \"boundary/m_max\" not found, set to: %s\n", ffmt_I(i8, 8, b->m_max));
  }
  if (gvec_nc_var_exists(&nc, "boundary/n_max")) {
    b->n_max = gvec_nc_get_int(&nc, "boundary/n_max");
    if ((b->nzeta - 1) / 2 < b->n_max) b->n_max = (b->nzeta - 1) / 2;
  } else {
    b->n_max = (b->nzeta - 1) / 2;
  }
  fprintf(gvec_out, "      \" boundary (m_max,n_max)\" is set to: %s%s\n", ffmt_I(i4a, 4, b->m_max), ffmt_I(i4b, 4, b->n_max));
  long n;
  b->theta = gvec_nc_get_double_array(&nc, "boundary/theta(:)", 1, &n, NULL, 0, NULL);
  b->zeta = gvec_nc_get_double_array(&nc, "boundary/zeta(:)", 1, &n, NULL, 0, NULL);
  b->X = gvec_nc_get_double_array(&nc, "boundary/X(::)", 1, &n, NULL, 0, NULL);
  if (n != (long)b->ntheta * b->nzeta) GVEC_ABORT(NULL, "boundaryFromFile: boundary/X has not the size ntheta*nzeta");
  b->Y = gvec_nc_get_double_array(&nc, "boundary/Y(::)", 1, &n, NULL, 0, NULL);
  if (n != (long)b->ntheta * b->nzeta) GVEC_ABORT(NULL, "boundaryFromFile: boundary/Y has not the size ntheta*nzeta");
  gvec_nc_close(&nc);
}

void gvec_bff_free(gvec_bff *b) {
  free(b->theta); free(b->zeta); free(b->X); free(b->Y);
  memset(b, 0, sizeof *b);
}

/* one variable: X_fbase%initDOF(points*scale) [+ change_base to the target base] */
static void to_modes(const gvec_bff *b, const gvec_fbase *target, const double *P, double scale, const int mn_max_pts[2],
                     double *out) {
  int np = b->ntheta * b->nzeta, mn_nyq[2] = {b->ntheta, b->nzeta};
  double *g = gvec_malloc(sizeof(double) * (size_t)np);
  for (int i = 0; i < np; i++) g[i] = P[i] * scale;
  double tzs[2] = {b->theta[0], b->zeta[0]};
  gvec_fbase fb;
  if (target->mn_max[0] <= mn_max_pts[0] && target->mn_max[1] <= mn_max_pts[1]) {
    gvec_fbase_init(&fb, target->mn_max, mn_nyq, b->nfp, gvec_sin_cos_map(target->sin_cos), target->exclude_mn_zero);
    gvec_fbase_initDOF(&fb, g, tzs, out);
  } else {
    gvec_fbase_init(&fb, mn_max_pts, mn_nyq, b->nfp, gvec_sin_cos_map(target->sin_cos), target->exclude_mn_zero);
    double *xy = gvec_malloc(sizeof(double) * (size_t)fb.modes);
    gvec_fbase_initDOF(&fb, g, tzs, xy);
    gvec_fbase_change_base(target, &fb, 1, 1, xy, out);
    free(xy);
  }
  gvec_fbase_free(&fb);
  free(g);
}

static double max_err(const gvec_bff *b, const gvec_fbase *f, const double *dofs, const double *P, double scale) {
  int np = b->ntheta * b->nzeta;
  double *xn = gvec_malloc(sizeof(double) * 2 * (size_t)np), *y = gvec_malloc(sizeof(double) * (size_t)np);
  int i = 0;
  for (int nI = 0; nI < b->nzeta; nI++)
    for (int mI = 0; mI < b->ntheta; mI++, i++) { xn[2 * i] = b->theta[mI]; xn[2 * i + 1] = b->zeta[nI]; }
  gvec_fbase_evalDOF_xn(f, np, xn, 0, dofs, y);
  double m = 0.0;
  for (i = 0; i < np; i++) {
    double d = fabs(y[i] / scale - P[i]);
    if (d > m || isnan(d)) m = d; /* MAXVAL */
  }
  free(xn); free(y);
  return m;
}

void gvec_bff_convert_to_modes(const gvec_bff *b, const gvec_fbase *x1, const gvec_fbase *x2, double *X1_b, double *X2_b,
                               double scale) {
  fprintf(gvec_out, "  CONVERT BOUNDARY FROM POINTS TO MODES:\n");
  if (b->nfp != x1->nfp)
    GVEC_ABORT("InvalidParameterError", " error in convert boundary to modes, nfp from GVEC parameterfile does not match to nfp of boundary file");
  int pts[2] = {(b->ntheta - 1) / 2, (b->nzeta - 1) / 2};
  char a[8], c[8], d[8], e[8], f[8], g[8], h[8], k[8], l[8], m[8];
  fprintf(gvec_out, "       from X,Y(ntheta= %s, nzeta= %s), lasym=%s\n", ffmt_I(a, 4, b->ntheta), ffmt_I(c, 4, b->nzeta),
          b->lasym == 0 ? "symmetric" : "asymetric");
  fprintf(gvec_out, "       => X1 %s, (m_max,n_max)= (%s%s)=>(%s%s) , X2 %s, (m_max,n_max)= (%s%s)=>(%s%s)\n",
          gvec_sin_cos_map(x1->sin_cos), ffmt_I(d, 4, pts[0]), ffmt_I(e, 4, pts[1]), ffmt_I(f, 4, x1->mn_max[0]),
          ffmt_I(g, 4, x1->mn_max[1]), gvec_sin_cos_map(x2->sin_cos), ffmt_I(h, 4, pts[0]), ffmt_I(k, 4, pts[1]),
          ffmt_I(l, 4, x2->mn_max[0]), ffmt_I(m, 4, x2->mn_max[1]));
  to_modes(b, x1, b->X, scale, pts, X1_b);
  to_modes(b, x2, b->Y, scale, pts, X2_b);
  char e1[16], e2[16];
  fprintf(gvec_out, "       => APPROXIMATION ERROR COMPARED TO INPUT POINTS:\n");
  fprintf(gvec_out, "           max(|X1_fourier-X_input|)=%s\n", ffmt_E(e1, 11, 3, max_err(b, x1, X1_b, b->X, scale)));
  fprintf(gvec_out, "           max(|X2_fourier-Y_input|)%s\n", ffmt_E(e2, 11, 3, max_err(b, x2, X2_b, b->Y, scale)));
  fprintf(gvec_out, "  ... CONVERT BOUNDARY DONE.\n");
}
