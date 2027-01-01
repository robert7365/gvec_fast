/* Port of the GVEC v1.5.1 coordinate maps 21 (axisNB) and 20 (Frenet), see hmap.h and docs/design_hmap.md.
 * Expressions are written with the Fortran operand order and parenthesisation, so that gcc contracts them into the
 * same FMAs as gfortran. SUM over 3-vectors is a fully unrolled, fused chain in gfortran (dot3). */
#include "hmap.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "linalg.h"
#include "ncfile.h"
#include "readin.h"
#include "vecmath.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double TWOPI = 2.0 * 3.14159265358979323846264338327950288;

/* SUM(a*b) for 3-vectors: s=0; s=s+a(1)*b(1); ... contracted to FMAs */
static inline double dot3(const double *a, const double *b) {
  return fma(a[2], b[2], fma(a[1], b[1], fma(a[0], b[0], 0.0)));
}
/* SUM(a*b) for 3-vectors where gfortran SLP-vectorizes the first two components: products of components 1,2 rounded
 * and added to 0 one after the other, component 3 fused (same pattern as gvec_fdot). Seen in eval_Jh, eval_Jh_aux. */
static inline double dot3v(const double *a, const double *b) {
  double p0 = a[0] * b[0], p1 = a[1] * b[1];
  GVEC_NOFUSE(p0); GVEC_NOFUSE(p1);
  return fma(a[2], b[2], (0.0 + p0) + p1);
}
/* SUM(a) for 3-vectors */
static inline double sum3(const double *a) { return ((0.0 + a[0]) + a[1]) + a[2]; }
/* CROSS (globals.F90, not inlined by gfortran): v1(2)*v2(3)-v1(3)*v2(2) with the first product fused, ... */
static inline void cross(const double *v1, const double *v2, double *c) {
  double p0 = v1[2] * v2[1], p1 = v1[0] * v2[2], p2 = v1[1] * v2[0];
  GVEC_NOFUSE(p0); GVEC_NOFUSE(p1); GVEC_NOFUSE(p2);
  c[0] = fma(v1[1], v2[2], -p0);
  c[1] = fma(v1[2], v2[0], -p1);
  c[2] = fma(v1[0], v2[1], -p2);
}

/* =================================================================================== id 21: axisNB */

/* rodrigues rotation about the z axis through the origin */
static void rodrigues(const double *pos, double angle, double *out) {
  const double axis[3] = {0.0, 0.0, 1.0};
  double c[3], ca = cos(angle), sa = sin(angle), av = dot3(axis, pos);
  cross(axis, pos, c);
  for (int i = 0; i < 3; i++) out[i] = pos[i] * ca + c[i] * sa + axis[i] * av * (1.0 - ca);
}

static double dist2_rot(const double *b, const double *a, double angle) {
  double r[3], d[3];
  rodrigues(a, angle, r);
  for (int i = 0; i < 3; i++) d[i] = (b[i] - r[i]) * (b[i] - r[i]);
  return sum3(d);
}

/* The frame and its zeta derivatives are a pure function of the map and of zeta, and pygvec evaluates them at long
 * lists of points that repeat the same few hundred zeta values (every (rho, theta) of a grid has the same zeta
 * set). Each evaluation costs about 70 us (sin/cos and DGEMV over all frame modes), so the results are kept in a
 * direct-mapped cache keyed by the exact bits of zeta. A hit returns exactly the numbers that would be computed
 * again, so results do not change. The cache is dropped whenever a map is created or freed (the generation counter),
 * because a new map can live at the same address. Not thread-safe, like the rest of the library. */
#define TNB_CACHE_SIZE 131072
typedef struct {
  const gvec_hmap *h;
  unsigned long gen;
  unsigned long long zbits;
  int second;
  double v[9][3]; /* X0, T, N, B, Np, Bp, Tp, Npp, Bpp */
} tnb_entry;
static tnb_entry tnb_cache[TNB_CACHE_SIZE];
static unsigned long hmap_generation = 1;

static void axisNB_eval_TNB_compute(const gvec_hmap *h, double zeta, double X0[3], double T[3], double N[3], double B[3],
                                    double Np[3], double Bp[3], double *Tp, double *Npp, double *Bpp);

void gvec_hmap_axisNB_eval_TNB(const gvec_hmap *h, double zeta, double X0[3], double T[3], double N[3], double B[3],
                               double Np[3], double Bp[3], double *Tp, double *Npp, double *Bpp) {
  int second = Tp || Npp || Bpp;
  unsigned long long zb;
  memcpy(&zb, &zeta, sizeof zb);
  tnb_entry *e = &tnb_cache[(size_t)((zb * 0x9E3779B97F4A7C15ULL) >> 47) & (TNB_CACHE_SIZE - 1)];
  if (!(e->h == h && e->gen == hmap_generation && e->zbits == zb && (e->second || !second))) {
    double *o[9] = {e->v[0], e->v[1], e->v[2], e->v[3], e->v[4], e->v[5], e->v[6], e->v[7], e->v[8]};
    axisNB_eval_TNB_compute(h, zeta, o[0], o[1], o[2], o[3], o[4], o[5], second ? o[6] : NULL, second ? o[7] : NULL,
                            second ? o[8] : NULL);
    e->h = h; e->gen = hmap_generation; e->zbits = zb; e->second = second;
  }
  memcpy(X0, e->v[0], sizeof(double) * 3);
  memcpy(T, e->v[1], sizeof(double) * 3);
  memcpy(N, e->v[2], sizeof(double) * 3);
  memcpy(B, e->v[3], sizeof(double) * 3);
  memcpy(Np, e->v[4], sizeof(double) * 3);
  memcpy(Bp, e->v[5], sizeof(double) * 3);
  if (Tp) memcpy(Tp, e->v[6], sizeof(double) * 3);
  if (Npp) memcpy(Npp, e->v[7], sizeof(double) * 3);
  if (Bpp) memcpy(Bpp, e->v[8], sizeof(double) * 3);
}

static void axisNB_eval_TNB_compute(const gvec_hmap *h, double zeta, double X0[3], double T[3], double N[3], double B[3],
                                    double Np[3], double Bp[3], double *Tp, double *Npp, double *Bpp) {
  int modes = h->fb_hat.modes, three = 3, one = 1;
  double alpha = 1.0, beta = 0.0, x[2] = {0.0, zeta};
  double *bx = gvec_malloc(sizeof(double) * (size_t)modes * 3);
  double *bdz = bx + modes, *bdzz = bx + 2 * modes;
  double X0h[3], Th[3], Nh[3], Bh[3], Nph[3], Bph[3], Tph[3], Npph[3], Bpph[3];
  gvec_fbase_eval_xn(&h->fb_hat, 0, 1, x, bx);
  gvec_fbase_eval_xn(&h->fb_hat, DERIV_ZETA, 1, x, bdz);
  /* __MATVEC_N: DGEMV('N', 3, modes, 1.0, Mat, 3, vec, 1, 0.0, y, 1) */
#define MATVEC_N(y, M, v) dgemv_("N", &three, &modes, &alpha, (M), &three, (v), &one, &beta, (y), &one, 1)
  MATVEC_N(X0h, h->xyz_hat, bx);
  MATVEC_N(Nh, h->Nxyz_hat, bx);
  MATVEC_N(Bh, h->Bxyz_hat, bx);
  MATVEC_N(Th, h->xyz_hat, bdz);
  MATVEC_N(Nph, h->Nxyz_hat, bdz);
  MATVEC_N(Bph, h->Bxyz_hat, bdz);
  int second = Tp || Npp || Bpp;
  if (second) {
    gvec_fbase_eval_xn(&h->fb_hat, DERIV_ZETA_ZETA, 1, x, bdzz);
    MATVEC_N(Tph, h->xyz_hat, bdzz);
    MATVEC_N(Npph, h->Nxyz_hat, bdzz);
    MATVEC_N(Bpph, h->Bxyz_hat, bdzz);
  }
#undef MATVEC_N
  free(bx);
  double c = cos(zeta), s = sin(zeta), g = (double)h->sgn_rot, g2 = (double)(2 * h->sgn_rot);
  X0[0] = X0h[0] * c - g * X0h[1] * s;
  X0[1] = X0h[1] * c + g * X0h[0] * s;
  X0[2] = X0h[2];
  T[0] = (Th[0] - g * X0h[1]) * c - (g * Th[1] + X0h[0]) * s;
  T[1] = (Th[1] + g * X0h[0]) * c + (g * Th[0] - X0h[1]) * s;
  T[2] = Th[2];
  N[0] = Nh[0] * c - g * Nh[1] * s;
  N[1] = Nh[1] * c + g * Nh[0] * s;
  N[2] = Nh[2];
  Np[0] = (Nph[0] - g * Nh[1]) * c - (g * Nph[1] + Nh[0]) * s;
  Np[1] = (Nph[1] + g * Nh[0]) * c + (g * Nph[0] - Nh[1]) * s;
  Np[2] = Nph[2];
  B[0] = Bh[0] * c - g * Bh[1] * s;
  B[1] = Bh[1] * c + g * Bh[0] * s;
  B[2] = Bh[2];
  Bp[0] = (Bph[0] - g * Bh[1]) * c - (g * Bph[1] + Bh[0]) * s;
  Bp[1] = (Bph[1] + g * Bh[0]) * c + (g * Bph[0] - Bh[1]) * s;
  Bp[2] = Bph[2];
  /* (Xpp_hat(1)-2*g*Xp_hat(2)-X_hat(1))*c - (g*(Xpp_hat(2)-X_hat(2))+2*Xp_hat(1))*s, ... */
#define SECOND(out, pp, p, x0)                                                            \
  do {                                                                                    \
    (out)[0] = ((pp)[0] - g2 * (p)[1] - (x0)[0]) * c - (g * ((pp)[1] - (x0)[1]) + 2.0 * (p)[0]) * s; \
    (out)[1] = ((pp)[1] + g2 * (p)[0] - (x0)[1]) * c + (g * ((pp)[0] - (x0)[0]) - 2.0 * (p)[1]) * s; \
    (out)[2] = (pp)[2];                                                                   \
  } while (0)
  if (Tp) SECOND(Tp, Tph, Th, X0h);
  if (Npp) SECOND(Npp, Npph, Nph, Nh);
  if (Bpp) SECOND(Bpp, Bpph, Bph, Bh);
#undef SECOND
}

static void check_field_periodicity(const gvec_hmap *h, int sgn_rot, int *error_nfp) {
  double dzeta_fp = TWOPI / (double)h->nfp;
  double X0a[3], Ta[3], Na[3], Ba[3], Npa[3], Bpa[3], X0b[3], Nb[3], Bb[3], u[3], v[3];
  *error_nfp = 0;
  for (int ifp = 0; ifp <= h->nfp; ifp++) {
    int ex = 0, en = 0, eb = 0;
    for (int iz = 0; iz < h->nzeta; iz++) {
      gvec_hmap_axisNB_eval_TNB(h, h->zeta[iz] + ifp * dzeta_fp, X0a, Ta, Na, Ba, Npa, Bpa, NULL, NULL, NULL);
      gvec_hmap_axisNB_eval_TNB(h, h->zeta[iz] + (ifp + 1) * dzeta_fp, X0b, Ta, Nb, Bb, Npa, Bpa, NULL, NULL, NULL);
      double ang = sgn_rot * dzeta_fp;
      if (!(dist2_rot(X0b, X0a, ang) < 1.0e-12)) ex++;
      for (int i = 0; i < 3; i++) { u[i] = X0b[i] + Nb[i]; v[i] = X0a[i] + Na[i]; }
      if (!(dist2_rot(u, v, ang) < 1.0e-12)) en++;
      for (int i = 0; i < 3; i++) { u[i] = X0b[i] + Bb[i]; v[i] = X0a[i] + Ba[i]; }
      if (!(dist2_rot(u, v, ang) < 1.0e-12)) eb++;
    }
    if (ex != 0) {
      fprintf(gvec_out, " problem in CheckFieldPeriodicity: at least one pair of two axis points do not match at NFP\n");
      *error_nfp = -10;
      if (en != 0) {
        fprintf(gvec_out, " problem in CheckFieldPeriodicity: at least one pair of two normal vectors do not match at NFP\n");
        *error_nfp = -20;
      } else if (eb != 0) {
        fprintf(gvec_out, " problem in CheckFieldPeriodicity: at least one pair of two bi-normal vectors do not match at NFP\n");
        *error_nfp = -30;
      }
    }
  }
}

void gvec_hmap_axisNB_init_params(gvec_hmap *h, const char *ncfile, int nvisu) {
  hmap_generation++;
  memset(h, 0, sizeof *h);
  h->which_hmap = 21;
  fprintf(gvec_out, "INIT HMAP :: axisNB FRAME OF A CLOSED CURVE ...\n");
  snprintf(h->ncfile, sizeof h->ncfile, "%s", ncfile);
  /* ReadNETCDF */
  gvec_ncfile nc;
  gvec_nc_open(&nc, h->ncfile);
  fprintf(gvec_out, "    READ AXIS FILE \"%s\" in NETCDF format ...\n", h->ncfile);
  h->nfp = gvec_nc_get_int(&nc, "NFP");
  h->nzeta = gvec_nc_get_int(&nc, "axis/nzeta");
  if (h->nzeta == 0) GVEC_ABORT(NULL, "hmap_axisNB(G-Frame): sf%%nzeta must be set before allocation");
  long n;
  h->zeta = gvec_nc_get_double_array(&nc, "axis/zeta(:)", 1, &n, NULL, 0, NULL);
  h->xyz = gvec_nc_get_double_array(&nc, "axis/xyz(::)", 1, &n, NULL, 0, NULL);
  h->Nxyz = gvec_nc_get_double_array(&nc, "axis/Nxyz(::)", 1, &n, NULL, 0, NULL);
  h->Bxyz = gvec_nc_get_double_array(&nc, "axis/Bxyz(::)", 1, &n, NULL, 0, NULL);
  if (n != 3L * h->nfp * h->nzeta) GVEC_ABORT(NULL, "hmap_axisNB(G-Frame): axis arrays must have size (3,nfp*nzeta)");
  gvec_nc_close(&nc);
  fprintf(gvec_out, "    ...DONE.\n");

  int nz = h->nzeta, nfp = h->nfp, ntot = nz * nfp;
  h->sgn_rot = 1;
  if (nfp > 2) {
    if (dist2_rot(h->xyz + 3 * nz, h->xyz, TWOPI / (double)nfp) < 1.0e-12) h->sgn_rot = 1;
    else if (dist2_rot(h->xyz + 3 * nz, h->xyz, -TWOPI / (double)nfp) < 1.0e-12) h->sgn_rot = -1;
    else
      GVEC_ABORT("InitializationError", "hmap_axisNB(G-Frame): problem with check of field period rotation: point at zeta=0 does not rotate to point at zeta= +/-2pi/nfp.");
  }
  { char b[8]; fprintf(gvec_out, "    INFO: sign of the rotation from zeta=0 to zeta=2pi/nfp is: %s\n", ffmt_I(b, 2, h->sgn_rot)); }
  h->n_max = (nz - 1) / 2;
  int mn_max[2] = {0, h->n_max}, mn_nyq[2] = {1, nz};
  gvec_fbase_init(&h->fb_hat, mn_max, mn_nyq, nfp, "_sincos_", 0);
  int modes = h->fb_hat.modes;
  h->xyz_hat = gvec_malloc(sizeof(double) * 3 * (size_t)modes);
  h->Nxyz_hat = gvec_malloc(sizeof(double) * 3 * (size_t)modes);
  h->Bxyz_hat = gvec_malloc(sizeof(double) * 3 * (size_t)modes);
  double *cosz = gvec_malloc(sizeof(double) * (size_t)ntot), *sinz = gvec_malloc(sizeof(double) * (size_t)ntot);
  for (int i = 1; i <= nfp; i++) {
    double sh = TWOPI * ((double)(i - 1) / (double)nfp);
    double *co = cosz + nz * (i - 1), *si = sinz + nz * (i - 1);
    for (int k = 0; k < nz; k++) co[k] = cos(h->zeta[k] + sh);
    for (int k = 0; k < nz; k++) si[k] = sin(h->zeta[k] + sh);
  }
  /* transform_to_hat */
  double *to_hat = gvec_malloc(sizeof(double) * 3 * (size_t)ntot), *g = gvec_malloc(sizeof(double) * (size_t)nz);
  double tzs[2] = {0.0, h->zeta[0]}, sg = (double)h->sgn_rot;
  const double *in[3] = {h->xyz, h->Nxyz, h->Bxyz};
  double *out[3] = {h->xyz_hat, h->Nxyz_hat, h->Bxyz_hat};
  const char *msg[3] = {"xyz to xyzhat", "Nxyz to Nxyzhat", "Bxyz to Bxyzhat"};
  for (int v = 0; v < 3; v++) {
    const double *X = in[v];
    for (int p = 0; p < ntot; p++) to_hat[3 * p] = X[3 * p] * cosz[p] + sg * X[3 * p + 1] * sinz[p];
    for (int p = 0; p < ntot; p++) to_hat[3 * p + 1] = X[3 * p + 1] * cosz[p] - sg * X[3 * p] * sinz[p];
    for (int p = 0; p < ntot; p++) to_hat[3 * p + 2] = X[3 * p + 2];
    int bad = 0;
    double chk[3];
    for (int i = 2; i <= nfp; i++) {
      for (int c = 0; c < 3; c++) {
        double m = 0.0;
        for (int k = 0; k < nz; k++) m = fmax(m, fabs(to_hat[3 * k + c] - to_hat[3 * (nz * (i - 1) + k) + c]));
        chk[c] = m;
        if (m > 1.0e-12) bad = 1;
      }
      (void)chk;
    }
    if (bad) {
      for (int i = 2; i <= nfp; i++) {
        char a[8], e1[16], e2[16], e3[16];
        for (int c = 0; c < 3; c++) {
          double m = 0.0;
          for (int k = 0; k < nz; k++) m = fmax(m, fabs(to_hat[3 * k + c] - to_hat[3 * (nz * (i - 1) + k) + c]));
          chk[c] = m;
        }
        fprintf(gvec_out, "fp=1 vs fp=%s, check_xyz=%s%s%s\n", ffmt_I(a, 4, i), ffmt_E(e1, 9, 2, chk[0]),
                ffmt_E(e2, 9, 2, chk[1]), ffmt_E(e3, 9, 2, chk[2]));
      }
      GVEC_ABORT("InitializationError", "hmap_axisNB(G-Frame): transform from cartesian to hat coordinates%s yields non-field periodic data!", msg[v]);
    }
    double *dof = gvec_malloc(sizeof(double) * (size_t)modes);
    for (int c = 0; c < 3; c++) {
      for (int k = 0; k < nz; k++) g[k] = to_hat[3 * k + c];
      gvec_fbase_initDOF(&h->fb_hat, g, tzs, dof);
      for (int j = 0; j < modes; j++) out[v][c + 3 * j] = dof[j];
    }
    free(dof);
  }
  free(to_hat); free(g); free(cosz); free(sinz);
  if (nvisu > 0) GVEC_ABORT("NotImplementedError", "hmap_axisNB: visualization (hmap_nvisu>0) is not ported");
  int error_nfp;
  check_field_periodicity(h, h->sgn_rot, &error_nfp);
  if (error_nfp < 0) GVEC_ABORT("InitializationError", "hmap_axisNB(G-Frame): check Field Periodicity failed!");
  /* right-handedness T.(N x B) > 0 */
  double min_Jh = HUGE_VAL, max_Jh = -HUGE_VAL;
  for (int i = 1; i <= 97; i++) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3], NxB[3];
    gvec_hmap_axisNB_eval_TNB(h, TWOPI * (double)(i - 1) / (h->nfp * 97.0), X0, T, N, B, Np, Bp, NULL, NULL, NULL);
    cross(N, B, NxB);
    double Jh = dot3(T, NxB);
    min_Jh = fmin(min_Jh, Jh);
    max_Jh = fmax(max_Jh, Jh);
  }
  if (min_Jh < 0.0) {
    if (max_Jh < 0.0)
      GVEC_ABORT("InitializationError", "hmap_axisNB(G-Frame): Jacobian evaluated at X0: negative everywhere, left-handed coordinates");
    GVEC_ABORT("InitializationError", "hmap_axisNB(G-Frame): Jacobian evaluated at X0: positive and negative values found!");
  }
  fprintf(gvec_out, "...DONE\n");
}

static void axisNB_init_aux(const gvec_hmap *h, double zeta, int do2, gvec_hmap_aux *xv) {
  memset(xv, 0, sizeof *xv);
  xv->do_2nd_der = do2;
  xv->zeta = zeta;
  if (do2) gvec_hmap_axisNB_eval_TNB(h, zeta, xv->X0, xv->T, xv->N, xv->B, xv->Np, xv->Bp, xv->Tp, xv->Npp, xv->Bpp);
  else gvec_hmap_axisNB_eval_TNB(h, zeta, xv->X0, xv->T, xv->N, xv->B, xv->Np, xv->Bp, NULL, NULL, NULL);
  cross(xv->N, xv->B, xv->NxB);
  cross(xv->Np, xv->B, xv->NpxB);
  cross(xv->N, xv->Bp, xv->NxBp);
  xv->NN = dot3(xv->N, xv->N);
  xv->BB = dot3(xv->B, xv->B);
  xv->NB = dot3(xv->N, xv->B);
  xv->NpN = dot3(xv->Np, xv->N);
  xv->NpB = dot3(xv->Np, xv->B);
  xv->BpN = dot3(xv->Bp, xv->N);
  xv->BpB = dot3(xv->Bp, xv->B);
}

/* Tq = T + q1*Np + q2*Bp */
static inline void tq3(const double *T, const double *Np, const double *Bp, double q1, double q2, double *Tq) {
  for (int i = 0; i < 3; i++) Tq[i] = T[i] + q1 * Np[i] + q2 * Bp[i];
}

static inline void axisNB_eval_all_e(const gvec_hmap_aux *xv, double q1, double q2, double dX1_dt, double dX2_dt,
                                     double dX1_dz, double dX2_dz, double *Jh, double *g_tt, double *g_tz,
                                     double *g_zz, double *Jh_dq1, double *g_tt_dq1, double *g_tz_dq1,
                                     double *g_zz_dq1, double *Jh_dq2, double *g_tt_dq2, double *g_tz_dq2,
                                     double *g_zz_dq2, double *g_t1, double *g_t2, double *g_z1, double *g_z2,
                                     double *Gh11, double *Gh22) {
  double Tq[3];
  tq3(xv->T, xv->Np, xv->Bp, q1, q2, Tq);
  double G11 = xv->NN, G21 = xv->NB, G22 = xv->BB;
  double G31 = dot3(xv->N, Tq), G32 = dot3(xv->B, Tq), G33 = dot3(Tq, Tq);
  *Gh11 = G11;
  *Gh22 = G22;
  *Jh = dot3(Tq, xv->NxB);
  *Jh_dq1 = dot3v(xv->Np, xv->NxB);
  *Jh_dq2 = dot3v(xv->Bp, xv->NxB);
  double t1 = G11 * dX1_dt + G21 * dX2_dt;
  double t2 = G21 * dX1_dt + G22 * dX2_dt;
  double z1 = G11 * dX1_dz + G21 * dX2_dz + G31;
  double z2 = G21 * dX1_dz + G22 * dX2_dz + G32;
  *g_t1 = t1; *g_t2 = t2; *g_z1 = z1; *g_z2 = z2;
  *g_tt = dX1_dt * t1 + dX2_dt * t2;
  *g_tz = dX1_dt * z1 + dX2_dt * z2;
  *g_zz = dX1_dz * (z1 + G31) + dX2_dz * (z2 + G32) + G33;
  *g_tt_dq1 = 0.0;
  *g_tt_dq2 = 0.0;
  *g_tz_dq1 = xv->NpN * dX1_dt + xv->NpB * dX2_dt;
  *g_tz_dq2 = xv->BpN * dX1_dt + xv->BpB * dX2_dt;
  *g_zz_dq1 = 2.0 * (dot3(xv->Np, Tq) + xv->NpN * dX1_dz + xv->NpB * dX2_dz);
  *g_zz_dq2 = 2.0 * (dot3(xv->Bp, Tq) + xv->BpN * dX1_dz + xv->BpB * dX2_dz);
}

/* =================================================================================== id 20: Frenet */

double gvec_hmap_frenet_sigma(const gvec_hmap *h, double zeta) {
  return h->omnig ? copysign(1.0, sin(h->nfp * zeta)) : 1.0;
}

static void eval_fourier1d(int n_max, const int *xn, const double *xc, const double *xs, double zeta, double *x,
                           double *xp, double *xpp, double *xppp, double *xp4) {
  int n = n_max + 1;
  double *w = gvec_malloc(sizeof(double) * (size_t)n * 7);
  double *cn = w, *sn = w + n, *xt = w + 2 * n, *xpt = w + 3 * n, *f2 = w + 4 * n, *f4 = w + 5 * n;
  for (int i = 0; i < n; i++) cn[i] = cos((double)xn[i] * zeta);
  for (int i = 0; i < n; i++) sn[i] = sin((double)xn[i] * zeta);
  for (int i = 0; i < n; i++) xt[i] = xc[i] * cn[i] + xs[i] * sn[i];
  for (int i = 0; i < n; i++) xpt[i] = (double)xn[i] * (-xc[i] * sn[i] + xs[i] * cn[i]);
  for (int i = 0; i < n; i++) { f2[i] = (double)(-(xn[i] * xn[i])); f4[i] = (double)(xn[i] * xn[i] * xn[i] * xn[i]); }
  double s = 0.0;
  for (int i = 0; i < n; i++) s = s + xt[i];
  *x = s;
  s = 0.0;
  for (int i = 0; i < n; i++) s = s + xpt[i];
  *xp = s;
  *xpp = gvec_fdot(n, f2, 1, xt, 1);
  *xppp = gvec_fdot(n, f2, 1, xpt, 1);
  *xp4 = gvec_fdot(n, f4, 1, xt, 1);
  free(w);
}

void gvec_hmap_frenet_eval_X0(const gvec_hmap *h, double zeta, double X0[3], double X0p[3], double X0pp[3],
                              double X0ppp[3], double *X0p4) {
  double R0, R0p, R0pp, R0ppp, R0p4, Z0p4;
  eval_fourier1d(h->n_max, h->Xn, h->rc, h->rs, zeta, &R0, &R0p, &R0pp, &R0ppp, &R0p4);
  eval_fourier1d(h->n_max, h->Xn, h->zc, h->zs, zeta, &X0[2], &X0p[2], &X0pp[2], &X0ppp[2], &Z0p4);
  double c = cos(zeta), s = sin(zeta);
  X0[0] = R0 * c;
  X0[1] = R0 * s;
  X0p[0] = R0p * c - R0 * s;
  X0p[1] = R0p * s + R0 * c;
  X0pp[0] = R0pp * c - 2.0 * R0p * s - R0 * c;
  X0pp[1] = R0pp * s + 2.0 * R0p * c - R0 * s;
  X0ppp[0] = R0ppp * c - 3.0 * R0pp * s - 3.0 * R0p * c + R0 * s;
  X0ppp[1] = R0ppp * s + 3.0 * R0pp * c - 3.0 * R0p * s - R0 * c;
  if (X0p4) {
    X0p4[0] = R0p4 * c - 4.0 * R0ppp * s - 6.0 * R0pp * c + 4.0 * R0p * s + R0 * c;
    X0p4[1] = R0p4 * s + 4.0 * R0ppp * c - 6.0 * R0pp * s - 4.0 * R0p * c + R0 * s;
    X0p4[2] = Z0p4;
  }
}

/* curve quantities used by the pointwise Frenet routines */
typedef struct {
  double X0[3], X0p[3], X0pp[3], X0ppp[3], X0p4[3], Bloc[3], T[3], N[3], B[3];
  double lp, absB, kappa, tau, sigma, lp_p, absB_p, kappa_p, tau_p;
} frenet_pt;

/* level: 0 = lp,kappa,sigma; 1 = + tau, T, B, N; 2 = + second derivative terms */
static void frenet_point(const gvec_hmap *h, double zeta, int level, frenet_pt *p) {
  gvec_hmap_frenet_eval_X0(h, zeta, p->X0, p->X0p, p->X0pp, p->X0ppp, level >= 2 ? p->X0p4 : NULL);
  p->lp = sqrt(dot3v(p->X0p, p->X0p));
  for (int i = 0; i < 3; i++) p->T[i] = p->X0p[i] / p->lp;
  cross(p->X0p, p->X0pp, p->Bloc);
  p->absB = sqrt(dot3v(p->Bloc, p->Bloc));
  p->kappa = p->absB / (p->lp * p->lp * p->lp);
  p->sigma = gvec_hmap_frenet_sigma(h, zeta);
  p->tau = dot3v(p->X0ppp, p->Bloc) / (p->absB * p->absB);
  for (int i = 0; i < 3; i++) p->B[i] = p->Bloc[i] / p->absB;
  cross(p->B, p->T, p->N);
  if (level >= 2) {
    double c[3], lp2 = p->lp * p->lp;
    p->lp_p = dot3v(p->X0pp, p->X0p) / p->lp;
    cross(p->X0p, p->X0ppp, c);
    p->absB_p = dot3v(p->Bloc, c) / p->absB;
    p->kappa_p = (p->absB_p * p->lp - 3.0 * p->absB * p->lp_p) / (lp2 * lp2);
    p->tau_p = (dot3v(p->X0p4, p->Bloc) * p->absB - 2.0 * dot3v(p->X0ppp, p->Bloc) * p->absB_p) /
               (p->absB * p->absB * p->absB);
  }
}

static void check_zero_curvature(const gvec_hmap *h) {
  int nz = (h->n_max + 1) * 8, cnt = 0;
  double *zeta = gvec_malloc(sizeof(double) * (size_t)nz);
  int *zero = gvec_calloc((size_t)nz, sizeof(int));
  for (int iz = 1; iz <= nz; iz++) {
    double X0[3], X0p[3], X0pp[3], X0ppp[3], B[3];
    zeta[iz - 1] = (double)(iz - 1) / (double)nz * TWOPI / h->nfp;
    gvec_hmap_frenet_eval_X0(h, zeta[iz - 1], X0, X0p, X0pp, X0ppp, NULL);
    double lp = sqrt(dot3v(X0p, X0p));
    cross(X0p, X0pp, B);
    double absB = sqrt(dot3v(B, B));
    double kappa = absB / (lp * lp * lp);
    zero[iz - 1] = kappa < 1.0e-8;
    cnt += zero[iz - 1];
  }
  int fail = 0;
  if (cnt > 0) {
    if (h->omnig) fail = !(zero[0] && zero[nz / 2] && cnt == 2);
    else fail = 1;
  }
  if (fail) {
    char e[24];
    for (int iz = 0; iz < nz; iz++)
      if (zero[iz]) fprintf(gvec_out, "         ...curvature <1e-8 at zeta/(2pi/nfp)=%s\n", ffmt_E(e, 15, 5, zeta[iz] * h->nfp / TWOPI));
    free(zeta); free(zero);
    if (h->omnig)
      GVEC_ABORT("InitializationError", "hmap_frenet checkZeroCurvature with omnig=True: found additional points with zero curvature");
    GVEC_ABORT("InitializationError", "hmap_frenet checkZeroCurvature with omnig=False: found points with zero curvature");
  }
  free(zeta); free(zero);
}

void gvec_hmap_frenet_init_params(gvec_hmap *h, int nfp, int n_max, int nvisu, const double *rc, const double *rs,
                                  const double *zc, const double *zs, int omnig) {
  memset(h, 0, sizeof *h);
  h->which_hmap = 20;
  fprintf(gvec_out, "    INIT HMAP :: FRENET FRAME OF A CLOSED CURVE ...\n");
  h->nfp = nfp;
  if (h->nfp <= 0) GVEC_ABORT("MissingParameterError", "hmap_frenet init: nfp > 0 not fulfilled!");
  h->n_max = n_max;
  size_t sz = sizeof(double) * (size_t)(n_max + 1);
  h->Xn = gvec_malloc(sizeof(int) * (size_t)(n_max + 1));
  for (int n = 0; n <= n_max; n++) h->Xn[n] = n * nfp;
  h->rc = gvec_malloc(sz); memcpy(h->rc, rc, sz);
  h->rs = gvec_malloc(sz); memcpy(h->rs, rs, sz);
  h->zc = gvec_malloc(sz); memcpy(h->zc, zc, sz);
  h->zs = gvec_malloc(sz); memcpy(h->zs, zs, sz);
  h->omnig = omnig;
  if (!(h->rc[0] > 0.0)) GVEC_ABORT("InitializationError", "hmap_frenet init: condition rc(n=0) > 0 not fulfilled!");
  if (nvisu > 0) GVEC_ABORT("NotImplementedError", "hmap_frenet: visualization (hmap_nvisu>0) is not ported");
  check_zero_curvature(h);
  fprintf(gvec_out, "    ...DONE.\n");
}

static void frenet_init_aux(const gvec_hmap *h, double zeta, int do2, gvec_hmap_aux *xv) {
  frenet_pt p;
  memset(xv, 0, sizeof *xv);
  xv->do_2nd_der = do2;
  xv->zeta = zeta;
  gvec_hmap_frenet_eval_X0(h, zeta, p.X0, p.X0p, p.X0pp, p.X0ppp, do2 ? p.X0p4 : NULL);
  memcpy(xv->X0, p.X0, sizeof p.X0);
  xv->lp = sqrt(dot3v(p.X0p, p.X0p));
  for (int i = 0; i < 3; i++) xv->T[i] = p.X0p[i] / xv->lp;
  cross(p.X0p, p.X0pp, p.Bloc);
  double absB = sqrt(dot3v(p.Bloc, p.Bloc));
  xv->kappa = absB / (xv->lp * xv->lp * xv->lp);
  if (xv->kappa < 1.0e-8) {
    double r = zeta;
    gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet cannot evaluate frame at curvature < 1e-8 !");
  }
  xv->sigma = gvec_hmap_frenet_sigma(h, zeta);
  xv->tau = dot3v(p.X0ppp, p.Bloc) / (absB * absB);
  for (int i = 0; i < 3; i++) xv->B[i] = p.Bloc[i] / absB;
  cross(xv->B, xv->T, xv->N);
  if (do2) {
    double c[3], lp2 = xv->lp * xv->lp;
    xv->lp_p = dot3v(p.X0pp, p.X0p) / xv->lp;
    cross(p.X0p, p.X0ppp, c);
    double absB_p = dot3v(p.Bloc, c) / absB;
    xv->kappa_p = (absB_p * xv->lp - 3.0 * absB * xv->lp_p) / (lp2 * lp2);
    xv->tau_p = (dot3v(p.X0p4, p.Bloc) * absB - 2.0 * dot3v(p.X0ppp, p.Bloc) * absB_p) / (absB * absB * absB);
  }
}

static inline void frenet_eval_all_e(const gvec_hmap_aux *xv, double q1, double q2, double dX1_dt, double dX2_dt,
                                     double dX1_dz, double dX2_dz, double *Jh, double *g_tt, double *g_tz,
                                     double *g_zz, double *Jh_dq1, double *g_tt_dq1, double *g_tz_dq1,
                                     double *g_zz_dq1, double *Jh_dq2, double *g_tt_dq2, double *g_tz_dq2,
                                     double *g_zz_dq2, double *g_t1, double *g_t2, double *g_z1, double *g_z2,
                                     double *Gh11, double *Gh22) {
  double lp = xv->lp, tau = xv->tau, sigma = xv->sigma, kappa = xv->kappa;
  *Gh11 = 1.0;
  *Gh22 = 1.0;
  double G31 = -(lp * tau * q2), G32 = lp * tau * q1;
  double J1 = -(lp * sigma * kappa);
  *Jh_dq1 = J1;
  *Jh_dq2 = 0.0;
  double J = lp + J1 * q1;
  *Jh = J;
  double G33 = J * J + G31 * G31 + G32 * G32;
  double z1 = dX1_dz + G31, z2 = dX2_dz + G32;
  *g_t1 = dX1_dt; *g_t2 = dX2_dt; *g_z1 = z1; *g_z2 = z2;
  *g_tt = dX1_dt * dX1_dt + dX2_dt * dX2_dt;
  *g_tz = dX1_dt * z1 + dX2_dt * z2;
  *g_zz = dX1_dz * (z1 + G31) + dX2_dz * (z2 + G32) + G33;
  *g_tt_dq1 = 0.0;
  *g_tt_dq2 = 0.0;
  *g_tz_dq1 = lp * tau * dX2_dt;
  *g_tz_dq2 = -(lp * tau * dX1_dt);
  *g_zz_dq1 = 2.0 * (lp * tau * (dX2_dz + G32) + J * J1);
  *g_zz_dq2 = -(2.0 * lp * tau * (dX1_dz + G31));
}

/* =================================================================================== id 1: hmap_RZ */
/* Torus with X1 = R, X2 = Z and zeta the toroidal angle (hmap_RZ.F90):
 *   x = (R cos(zeta), -R sin(zeta), Z),  G = diag(1, 1, R^2),  Jh = R.
 * No parameters, no auxiliary data. The Fortran type overrides only eval_all and the pointwise routines; the "_aux"
 * variants are the defaults of c_hmap.F90, which call the pointwise routines with (q1, q2, xv%zeta), as done here. */

static void RZ_init(gvec_hmap *h) {
  hmap_generation++;
  memset(h, 0, sizeof *h);
  h->which_hmap = 1;
  h->nfp = -1;  /* not set by the map: nfp comes from the parameter file */
  h->n_max = 0;
  fprintf(gvec_out, "    INIT HMAP :: TORUS WITH X1:=R, X2:=Z, zeta := toroidal angle  ...\n");
  fprintf(gvec_out, "    ...DONE.\n");
}

static void RZ_init_aux(double zeta, int do2, gvec_hmap_aux *xv) {
  memset(xv, 0, sizeof *xv);
  xv->do_2nd_der = do2;
  xv->zeta = zeta;
}

static inline void RZ_eval_all_e(const gvec_hmap_aux *xv, double q1, double q2, double dX1_dt, double dX2_dt,
                                 double dX1_dz, double dX2_dz, double *Jh, double *g_tt, double *g_tz, double *g_zz,
                                 double *Jh_dq1, double *g_tt_dq1, double *g_tz_dq1, double *g_zz_dq1, double *Jh_dq2,
                                 double *g_tt_dq2, double *g_tz_dq2, double *g_zz_dq2, double *g_t1, double *g_t2,
                                 double *g_z1, double *g_z2, double *Gh11, double *Gh22) {
  (void)xv; (void)q2;
  *Gh11 = 1.0;
  *Gh22 = 1.0;
  *Jh = q1;
  *Jh_dq1 = 1.0;
  *Jh_dq2 = 0.0;
  *g_t1 = dX1_dt;
  *g_t2 = dX2_dt;
  *g_z1 = dX1_dz;
  *g_z2 = dX2_dz;
  *g_tt = dX1_dt * (*g_t1) + dX2_dt * (*g_t2);
  *g_tz = dX1_dt * (*g_z1) + dX2_dt * (*g_z2);
  *g_zz = dX1_dz * (*g_z1) + dX2_dz * (*g_z2) + q1 * q1;
  *g_tt_dq1 = 0.0;
  *g_tt_dq2 = 0.0;
  *g_tz_dq1 = 0.0;
  *g_tz_dq2 = 0.0;
  *g_zz_dq1 = 2.0 * q1;
  *g_zz_dq2 = 0.0;
}

static void RZ_eval(const double q[3], double x[3]) {
  double R = q[0], Z = q[1], zeta = q[2];
  x[0] = R * cos(zeta);
  x[1] = -R * sin(zeta);
  x[2] = Z;
}

/* gfortran SLP-vectorises the first two components (objdump of hmap_RZ.F90.o): qv3*q1 and the products with qv1 are
 * rounded, the product with qv3*q1 is fused into the difference (vfnmadd231pd):
 *   out1 = fma(-sin, qv3*q1, qv1*cos),  out2 = fma(-cos, qv3*q1, -(qv1*sin)) */
static void RZ_eval_dxdq(const double q[3], const double qv[3], double out[3]) {
  double sinzeta = sin(q[2]), coszeta = cos(q[2]);
  double t = qv[2] * q[0], p0 = qv[0] * coszeta, p1 = qv[0] * sinzeta;
  GVEC_NOFUSE(t); GVEC_NOFUSE(p0); GVEC_NOFUSE(p1);
  out[0] = fma(-sinzeta, t, p0);
  out[1] = fma(-coszeta, t, -p1);
  out[2] = qv[1];
}

static void RZ_get_dx_dqi(const double q[3], double d1[3], double d2[3], double d3[3]) {
  double sinzeta = sin(q[2]), coszeta = cos(q[2]);
  d1[0] = coszeta; d1[1] = -sinzeta; d1[2] = 0.0;
  d2[0] = 0.0; d2[1] = 0.0; d2[2] = 1.0;
  d3[0] = -q[0] * sinzeta; d3[1] = -q[0] * coszeta; d3[2] = 0.0;
}

static void RZ_get_ddx_dqij(const double q[3], double d11[3], double d12[3], double d13[3], double d22[3], double d23[3],
                            double d33[3]) {
  double sinzeta = sin(q[2]), coszeta = cos(q[2]);
  for (int i = 0; i < 3; i++) { d11[i] = 0.0; d12[i] = 0.0; d22[i] = 0.0; d23[i] = 0.0; }
  d13[0] = -sinzeta; d13[1] = -coszeta; d13[2] = 0.0;
  d33[0] = -q[0] * coszeta; d33[1] = q[0] * sinzeta; d33[2] = 0.0;
}

/* SUM(qL * (/qR1, qR2, qG1**2 * qR3/)): products 1 and 2 rounded and added in order, product 3 fused (objdump) */
#define RZ_SUM3(a, b) dot3v(a, b)
static double RZ_eval_gij(const double qL[3], const double qG[3], const double qR[3]) {
  double t[3] = {qR[0], qR[1], (qG[0] * qG[0]) * qR[2]};
  return RZ_SUM3(qL, t);
}

static double RZ_eval_gij_dq(const double qL[3], const double qG[3], const double qR[3], const double qv[3]) {
  return (qL[2] * 2.0 * qG[0] * qR[2]) * qv[0];
}

/* =================================================================================== generic */

void gvec_hmap_new(gvec_hmap *h, int which_hmap) {
  hmap_generation++; /* drops the cached frame values of earlier maps */
  gvec_enter_subregion("hmap");
  if (which_hmap == 21) {
    fprintf(gvec_out, "    INIT HMAP :: axisNB FRAME OF A CLOSED CURVE. GET PARAMETERS:\n");
    char *nc = readin_getstr("hmap_ncfile", NULL);
    int m1 = -1, nvisu = readin_getint("hmap_nvisu", &m1, 0);
    char ncfile[513];
    snprintf(ncfile, sizeof ncfile, "%.512s", nc); /* CHARACTER(LEN=512) */
    free(nc);
    for (int n = (int)strlen(ncfile); n > 0 && ncfile[n - 1] == ' '; n--) ncfile[n - 1] = '\0';
    gvec_hmap_axisNB_init_params(h, ncfile, nvisu);
  } else if (which_hmap == 20) {
    fprintf(gvec_out, "    INIT HMAP :: FRENET FRAME OF A CLOSED CURVE . GET PARAMETERS:\n");
    int nfp = readin_getint("hmap_nfp", NULL, 0);
    int n_max = readin_getint("hmap_n_max", NULL, 0);
    int m1 = -1, nvisu = readin_getint("hmap_nvisu", &m1, 0);
    double *z = gvec_calloc((size_t)(n_max + 1), sizeof(double));
    double *rc = gvec_malloc(sizeof(double) * (size_t)(n_max + 1) * 4), *rs = rc + n_max + 1;
    double *zc = rs + n_max + 1, *zs = zc + n_max + 1;
    readin_getrealarray("hmap_rc", n_max + 1, z, n_max + 1, 0, rc);
    readin_getrealarray("hmap_rs", n_max + 1, z, n_max + 1, 0, rs);
    readin_getrealarray("hmap_zc", n_max + 1, z, n_max + 1, 0, zc);
    readin_getrealarray("hmap_zs", n_max + 1, z, n_max + 1, 0, zs);
    int f0 = 0, omnig = readin_getlogical("hmap_omnig", &f0, 0);
    gvec_hmap_frenet_init_params(h, nfp, n_max, nvisu, rc, rs, zc, zs, omnig);
    free(z); free(rc);
  } else if (which_hmap == 1) {
    RZ_init(h);
  } else if (which_hmap == 3 || which_hmap == 10) {
    GVEC_ABORT("NotImplementedError", "hmap %d is not ported yet (only 1, 20 and 21)", which_hmap);
  } else {
    GVEC_ABORT(NULL, "this hmap choice does not exist  !");
  }
  h->which_hmap = which_hmap;
  gvec_exit_subregion("hmap");
}

void gvec_hmap_free(gvec_hmap *h) {
  hmap_generation++;
  free(h->zeta); free(h->xyz); free(h->Nxyz); free(h->Bxyz);
  free(h->xyz_hat); free(h->Nxyz_hat); free(h->Bxyz_hat);
  if (h->which_hmap == 21) gvec_fbase_free(&h->fb_hat);
  free(h->rc); free(h->rs); free(h->zc); free(h->zs); free(h->Xn);
  memset(h, 0, sizeof *h);
}

void gvec_hmap_init_aux(const gvec_hmap *h, double zeta, int do_2nd_der, gvec_hmap_aux *xv) {
  if (h->which_hmap == 21) axisNB_init_aux(h, zeta, do_2nd_der, xv);
  else if (h->which_hmap == 20) frenet_init_aux(h, zeta, do_2nd_der, xv);
  else if (h->which_hmap == 1) RZ_init_aux(zeta, do_2nd_der, xv);
  else GVEC_ABORT(NULL, "hmap_new_auxvar: this hmap class is not implemented  !");
}

void gvec_hmap_new_auxvar(const gvec_hmap *h, int nzeta, const double *zeta, int do_2nd_der, gvec_hmap_aux *xv) {
  for (int i = 0; i < nzeta; i++) gvec_hmap_init_aux(h, zeta[i], do_2nd_der, &xv[i]);
}

#define EVAL_ALL_LOOP(KERNEL)                                                                                     \
  for (int k = 0; k < n2; k++)                                                                                    \
    for (int j = 0; j < n1; j++)                                                                                  \
      for (int i = 0; i < n0; i++) {                                                                              \
        size_t p = (size_t)i + (size_t)n0 * ((size_t)j + (size_t)n1 * (size_t)k);                                 \
        const gvec_hmap_aux *a = &xv[dim_zeta == 1 ? i : (dim_zeta == 2 ? j : k)];                               \
        KERNEL(a, q1[p], q2[p], dX1_dt[p], dX2_dt[p], dX1_dz[p], dX2_dz[p], &Jh[p], &g_tt[p], &g_tz[p], &g_zz[p], \
               &Jh_dq1[p], &g_tt_dq1[p], &g_tz_dq1[p], &g_zz_dq1[p], &Jh_dq2[p], &g_tt_dq2[p], &g_tz_dq2[p],      \
               &g_zz_dq2[p], &g_t1[p], &g_t2[p], &g_z1[p], &g_z2[p], &Gh11[p], &Gh22[p]);                         \
      }

void gvec_hmap_eval_all(const gvec_hmap *h, const int ndims[3], int dim_zeta, const gvec_hmap_aux *xv,
                        const double *q1, const double *q2, const double *dX1_dt, const double *dX2_dt,
                        const double *dX1_dz, const double *dX2_dz,
                        double *Jh, double *g_tt, double *g_tz, double *g_zz,
                        double *Jh_dq1, double *g_tt_dq1, double *g_tz_dq1, double *g_zz_dq1,
                        double *Jh_dq2, double *g_tt_dq2, double *g_tz_dq2, double *g_zz_dq2,
                        double *g_t1, double *g_t2, double *g_z1, double *g_z2, double *Gh11, double *Gh22) {
  int n0 = ndims[0], n1 = ndims[1], n2 = ndims[2];
  if (dim_zeta < 1 || dim_zeta > 3) GVEC_ABORT(NULL, "hmap eval_all: dim_zeta must be 1, 2 or 3");
  if (h->which_hmap == 21) { EVAL_ALL_LOOP(axisNB_eval_all_e) }
  else if (h->which_hmap == 20) { EVAL_ALL_LOOP(frenet_eval_all_e) }
  else if (h->which_hmap == 1) { EVAL_ALL_LOOP(RZ_eval_all_e) }
  else GVEC_ABORT(NULL, "hmap eval_all: hmap not implemented");
}
#undef EVAL_ALL_LOOP

/* ----------------------------------------------------------------------------------- pointwise, id 21 */
void gvec_hmap_eval(const gvec_hmap *h, const double q[3], double x[3]) {
  double q1 = q[0], q2 = q[1], zeta = q[2];
  if (h->which_hmap == 1) {
    RZ_eval(q, x);
  } else if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, NULL, NULL, NULL);
    for (int i = 0; i < 3; i++) x[i] = X0[i] + (q1 * N[i] + q2 * B[i]);
  } else {
    frenet_pt p;
    gvec_hmap_frenet_eval_X0(h, zeta, p.X0, p.X0p, p.X0pp, p.X0ppp, NULL);
    p.lp = sqrt(dot3v(p.X0p, p.X0p));
    for (int i = 0; i < 3; i++) p.T[i] = p.X0p[i] / p.lp;
    cross(p.X0p, p.X0pp, p.B);
    p.absB = sqrt(dot3v(p.B, p.B));
    p.kappa = p.absB / (p.lp * p.lp * p.lp);
    double r = zeta * h->nfp / TWOPI;
    if (p.kappa < 1.0e-8) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet cannot evaluate frame at curvature < 1e-8 !");
    p.sigma = gvec_hmap_frenet_sigma(h, zeta);
    double Jh = p.lp * (1.0 - p.sigma * p.kappa * q1);
    if (Jh < 1.0e-12) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet, evaluation outside curvature radius (sigma*q1 >= 1./(kappa))");
    for (int i = 0; i < 3; i++) p.B[i] = p.B[i] / p.absB;
    cross(p.B, p.T, p.N);
    for (int i = 0; i < 3; i++) x[i] = p.X0[i] + p.sigma * (q1 * p.N[i] + q2 * p.B[i]);
  }
}

void gvec_hmap_eval_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv, double x[3]) {
  if (h->which_hmap == 1) {
    const double q[3] = {q1, q2, xv->zeta};
    RZ_eval(q, x);
  } else if (h->which_hmap == 21)
    for (int i = 0; i < 3; i++) x[i] = xv->X0[i] + (q1 * xv->N[i] + q2 * xv->B[i]);
  else
    for (int i = 0; i < 3; i++) x[i] = xv->X0[i] + xv->sigma * (q1 * xv->N[i] + q2 * xv->B[i]);
}

void gvec_hmap_eval_dxdq(const gvec_hmap *h, const double q[3], const double qv[3], double out[3]) {
  double q1 = q[0], q2 = q[1], zeta = q[2];
  if (h->which_hmap == 1) {
    RZ_eval_dxdq(q, qv, out);
  } else if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, NULL, NULL, NULL);
    for (int i = 0; i < 3; i++) out[i] = N[i] * qv[0] + B[i] * qv[1] + (T[i] + q1 * Np[i] + q2 * Bp[i]) * qv[2];
  } else {
    frenet_pt p;
    gvec_hmap_frenet_eval_X0(h, zeta, p.X0, p.X0p, p.X0pp, p.X0ppp, NULL);
    p.lp = sqrt(dot3v(p.X0p, p.X0p));
    for (int i = 0; i < 3; i++) p.T[i] = p.X0p[i] / p.lp;
    cross(p.X0p, p.X0pp, p.B);
    p.absB = sqrt(dot3v(p.B, p.B));
    p.kappa = p.absB / (p.lp * p.lp * p.lp);
    double r = zeta * h->nfp / TWOPI;
    if (p.kappa < 1.0e-8) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet cannot evaluate frame at curvature < 1e-8 !");
    p.sigma = gvec_hmap_frenet_sigma(h, zeta);
    double Jh = p.lp * (1.0 - p.sigma * p.kappa * q1);
    if (Jh < 1.0e-12) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet, evaluation outside curvature radius (sigma*q1 >= 1/(kappa))");
    p.tau = dot3v(p.X0ppp, p.B) / (p.absB * p.absB);
    for (int i = 0; i < 3; i++) p.B[i] = p.B[i] / p.absB;
    cross(p.B, p.T, p.N);
    for (int i = 0; i < 3; i++)
      out[i] = p.sigma * (p.N[i] * qv[0] + p.B[i] * qv[1]) +
               (Jh * p.T[i] + p.sigma * p.lp * p.tau * (p.B[i] * q1 - p.N[i] * q2)) * qv[2];
  }
}

void gvec_hmap_eval_dxdq_aux(const gvec_hmap *h, double q1, double q2, double q1v, double q2v, double q3v,
                             const gvec_hmap_aux *xv, double out[3]) {
  if (h->which_hmap == 1) {
    const double q[3] = {q1, q2, xv->zeta}, qv[3] = {q1v, q2v, q3v};
    RZ_eval_dxdq(q, qv, out);
  } else if (h->which_hmap == 21) {
    for (int i = 0; i < 3; i++)
      out[i] = xv->N[i] * q1v + xv->B[i] * q2v + (xv->T[i] + q1 * xv->Np[i] + q2 * xv->Bp[i]) * q3v;
  } else {
    double Jh = xv->lp * (1.0 - xv->sigma * xv->kappa * q1);
    for (int i = 0; i < 3; i++)
      out[i] = xv->sigma * (xv->N[i] * q1v + xv->B[i] * q2v) +
               (Jh * xv->T[i] + xv->sigma * xv->lp * xv->tau * (xv->B[i] * q1 - xv->N[i] * q2)) * q3v;
  }
}

void gvec_hmap_get_dx_dqi(const gvec_hmap *h, const double q[3], double d1[3], double d2[3], double d3[3]) {
  double q1 = q[0], q2 = q[1], zeta = q[2];
  if (h->which_hmap == 1) {
    RZ_get_dx_dqi(q, d1, d2, d3);
  } else if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, NULL, NULL, NULL);
    for (int i = 0; i < 3; i++) { d1[i] = N[i]; d2[i] = B[i]; d3[i] = T[i] + q1 * Np[i] + q2 * Bp[i]; }
  } else {
    frenet_pt p;
    frenet_point(h, zeta, 1, &p);
    for (int i = 0; i < 3; i++) {
      d1[i] = p.sigma * p.N[i];
      d2[i] = p.sigma * p.B[i];
      d3[i] = p.lp * ((1.0 - p.sigma * p.kappa * q1) * p.T[i] + p.sigma * p.tau * (p.B[i] * q1 - p.N[i] * q2));
    }
  }
}

void gvec_hmap_get_dx_dqi_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv, double d1[3],
                              double d2[3], double d3[3]) {
  if (h->which_hmap == 1) {
    const double q[3] = {q1, q2, xv->zeta};
    RZ_get_dx_dqi(q, d1, d2, d3);
  } else if (h->which_hmap == 21) {
    for (int i = 0; i < 3; i++) { d1[i] = xv->N[i]; d2[i] = xv->B[i]; d3[i] = xv->T[i] + q1 * xv->Np[i] + q2 * xv->Bp[i]; }
  } else {
    for (int i = 0; i < 3; i++) {
      d1[i] = xv->sigma * xv->N[i];
      d2[i] = xv->sigma * xv->B[i];
      d3[i] = xv->lp * ((1.0 - xv->sigma * xv->kappa * q1) * xv->T[i] + xv->sigma * xv->tau * (xv->B[i] * q1 - xv->N[i] * q2));
    }
  }
}

/* Frenet d^2x/dq3^2 and d^2x/dq1dq3 from the curve quantities */
static void frenet_ddx(double q1, double q2, double sigma, double lp, double kappa, double tau, double lp_p,
                       double kappa_p, double tau_p, const double *T, const double *N, const double *B, double d13[3],
                       double d23[3], double d33[3]) {
  for (int i = 0; i < 3; i++) {
    d13[i] = sigma * lp * (-(kappa * T[i]) + tau * B[i]);
    d23[i] = -(sigma * lp * tau * N[i]);
    d33[i] = lp_p * ((1.0 - sigma * kappa * q1) * T[i] + sigma * tau * (B[i] * q1 - N[i] * q2)) +
             lp * sigma * (-(kappa_p * q1 * T[i]) + tau_p * (B[i] * q1 - N[i] * q2) +
                           lp * ((1.0 - sigma * kappa * q1) * (kappa * N[i]) +
                                 sigma * tau * ((-(tau * N[i])) * q1 - ((-(kappa * T[i]) + tau * B[i])) * q2)));
  }
}

void gvec_hmap_get_ddx_dqij(const gvec_hmap *h, const double q[3], double d11[3], double d12[3], double d13[3],
                            double d22[3], double d23[3], double d33[3]) {
  double q1 = q[0], q2 = q[1], zeta = q[2];
  for (int i = 0; i < 3; i++) { d11[i] = 0.0; d12[i] = 0.0; d22[i] = 0.0; }
  if (h->which_hmap == 1) {
    RZ_get_ddx_dqij(q, d11, d12, d13, d22, d23, d33);
  } else if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3], Tp[3], Npp[3], Bpp[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, Tp, Npp, Bpp);
    for (int i = 0; i < 3; i++) { d13[i] = Np[i]; d23[i] = Bp[i]; d33[i] = Tp[i] + q1 * Npp[i] + q2 * Bpp[i]; }
  } else {
    frenet_pt p;
    frenet_point(h, zeta, 2, &p);
    frenet_ddx(q1, q2, p.sigma, p.lp, p.kappa, p.tau, p.lp_p, p.kappa_p, p.tau_p, p.T, p.N, p.B, d13, d23, d33);
  }
}

void gvec_hmap_get_ddx_dqij_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv, double d11[3],
                                double d12[3], double d13[3], double d22[3], double d23[3], double d33[3]) {
  for (int i = 0; i < 3; i++) { d11[i] = 0.0; d12[i] = 0.0; d22[i] = 0.0; }
  if (h->which_hmap == 1) {
    const double q[3] = {q1, q2, xv->zeta};
    RZ_get_ddx_dqij(q, d11, d12, d13, d22, d23, d33);
  } else if (h->which_hmap == 21) {
    for (int i = 0; i < 3; i++) { d13[i] = xv->Np[i]; d23[i] = xv->Bp[i]; d33[i] = xv->Tp[i] + q1 * xv->Npp[i] + q2 * xv->Bpp[i]; }
  } else {
    frenet_ddx(q1, q2, xv->sigma, xv->lp, xv->kappa, xv->tau, xv->lp_p, xv->kappa_p, xv->tau_p, xv->T, xv->N, xv->B,
               d13, d23, d33);
  }
}

double gvec_hmap_eval_Jh(const gvec_hmap *h, const double q[3]) {
  double q1 = q[0], q2 = q[1], zeta = q[2], r = zeta * h->nfp / TWOPI;
  if (h->which_hmap == 1) return q1;
  if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3], Tq[3], NxB[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, NULL, NULL, NULL);
    tq3(T, Np, Bp, q1, q2, Tq);
    cross(N, B, NxB);
    double Jh = dot3v(Tq, NxB);
    if (Jh < 1.0e-8) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_axisNB(G-Frame):  Jh<0");
    return Jh;
  }
  double X0[3], X0p[3], X0pp[3], X0ppp[3], B[3];
  gvec_hmap_frenet_eval_X0(h, zeta, X0, X0p, X0pp, X0ppp, NULL);
  double lp = sqrt(dot3v(X0p, X0p));
  cross(X0p, X0pp, B);
  double absB = sqrt(dot3v(B, B));
  double kappa = absB / (lp * lp * lp);
  if (kappa < 1.0e-8) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet cannot evaluate frame at curvature < 1e-8 !");
  double sigma = gvec_hmap_frenet_sigma(h, zeta);
  double Jh = lp * (1.0 - sigma * kappa * q1);
  if (Jh < 1.0e-8) gvec_abort_at(__FILE__, __LINE__, NULL, NULL, &r, "hmap_frenet, evaluation outside curvature radius, Jh<0");
  return Jh;
}

double gvec_hmap_eval_Jh_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv) {
  if (h->which_hmap == 1) return q1;
  if (h->which_hmap == 21) {
    double Tq[3];
    tq3(xv->T, xv->Np, xv->Bp, q1, q2, Tq);
    return dot3v(Tq, xv->NxB);
  }
  return xv->lp * (1.0 - xv->sigma * xv->kappa * q1);
}

/* SUM(( qv1*Np + qv2*Bp + qv3*(Tp+Npp*q1+Bpp*q2) )*NxB + qv3*( (T+Np*q1)*NxBp + (T+Bp*q2)*NpxB )) */
static double axisNB_Jh_dq(double q1, double q2, double v1, double v2, double v3, const double *T, const double *Np,
                           const double *Bp, const double *Tp, const double *Npp, const double *Bpp,
                           const double *NxB, const double *NxBp, const double *NpxB) {
  double a[3];
  for (int i = 0; i < 3; i++)
    a[i] = (v1 * Np[i] + v2 * Bp[i] + v3 * (Tp[i] + Npp[i] * q1 + Bpp[i] * q2)) * NxB[i] +
           v3 * ((T[i] + Np[i] * q1) * NxBp[i] + (T[i] + Bp[i] * q2) * NpxB[i]);
  return sum3(a);
}

double gvec_hmap_eval_Jh_dq(const gvec_hmap *h, const double q[3], const double qv[3]) {
  double q1 = q[0], q2 = q[1], zeta = q[2];
  if (h->which_hmap == 1) return qv[0];
  if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3], Tp[3], Npp[3], Bpp[3], NxB[3], NxBp[3], NpxB[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, Tp, Npp, Bpp);
    cross(N, B, NxB);
    cross(N, Bp, NxBp);
    cross(Np, B, NpxB);
    return axisNB_Jh_dq(q1, q2, qv[0], qv[1], qv[2], T, Np, Bp, Tp, Npp, Bpp, NxB, NxBp, NpxB);
  }
  frenet_pt p;
  frenet_point(h, zeta, 2, &p);
  return -(p.lp * p.sigma * p.kappa * qv[0]) + (p.lp_p - p.sigma * q1 * (p.lp_p * p.kappa + p.lp * p.kappa_p)) * qv[2];
}

double gvec_hmap_eval_Jh_dq_aux(const gvec_hmap *h, double q1, double q2, double q1v, double q2v, double q3v,
                                const gvec_hmap_aux *xv) {
  if (h->which_hmap == 1) return q1v;
  if (h->which_hmap == 21)
    return axisNB_Jh_dq(q1, q2, q1v, q2v, q3v, xv->T, xv->Np, xv->Bp, xv->Tp, xv->Npp, xv->Bpp, xv->NxB, xv->NxBp,
                        xv->NpxB);
  return -(xv->lp * xv->sigma * xv->kappa * q1v) +
         (xv->lp_p - xv->sigma * q1 * (xv->lp_p * xv->kappa + xv->lp * xv->kappa_p)) * q3v;
}

double gvec_hmap_eval_gij(const gvec_hmap *h, const double qL[3], const double qG[3], const double qR[3]) {
  double q1 = qG[0], q2 = qG[1], zeta = qG[2];
  if (h->which_hmap == 1) return RZ_eval_gij(qL, qG, qR);
  if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3], Tq[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, NULL, NULL, NULL);
    tq3(T, Np, Bp, q1, q2, Tq);
    return dot3(N, N) * qL[0] * qR[0] + dot3(B, B) * qL[1] * qR[1] + dot3(Tq, Tq) * qL[2] * qR[2] +
           dot3(N, B) * (qL[0] * qR[1] + qL[1] * qR[0]) + dot3(N, Tq) * (qL[0] * qR[2] + qL[2] * qR[0]) +
           dot3(B, Tq) * (qL[1] * qR[2] + qL[2] * qR[1]);
  }
  frenet_pt p;
  frenet_point(h, zeta, 1, &p);
  double Ga = -(p.lp * p.tau * q2), Gb = p.lp * p.tau * q1;
  double s = 1.0 - p.sigma * p.kappa * q1;
  double Gc = (p.lp * p.lp) * (s * s + p.tau * p.tau * (q1 * q1 + q2 * q2));
  return qL[0] * qR[0] + qL[1] * qR[1] + Gc * qL[2] * qR[2] + Ga * (qL[0] * qR[2] + qL[2] * qR[0]) +
         Gb * (qL[1] * qR[2] + qL[2] * qR[1]);
}

double gvec_hmap_eval_gij_aux(const gvec_hmap *h, double qL1, double qL2, double qL3, double q1, double q2, double qR1,
                              double qR2, double qR3, const gvec_hmap_aux *xv) {
  if (h->which_hmap == 1) {
    const double qL[3] = {qL1, qL2, qL3}, qG[3] = {q1, q2, xv->zeta}, qR[3] = {qR1, qR2, qR3};
    return RZ_eval_gij(qL, qG, qR);
  }
  if (h->which_hmap == 21) {
    double Tq[3];
    tq3(xv->T, xv->Np, xv->Bp, q1, q2, Tq);
    return xv->NN * qL1 * qR1 + xv->BB * qL2 * qR2 + dot3(Tq, Tq) * qL3 * qR3 + xv->NB * (qL1 * qR2 + qL2 * qR1) +
           dot3(xv->N, Tq) * (qL1 * qR3 + qL3 * qR1) + dot3(xv->B, Tq) * (qL2 * qR3 + qL3 * qR2);
  }
  double Ga = -(xv->lp * xv->tau * q2), Gb = xv->lp * xv->tau * q1;
  double t = xv->lp * (1.0 - xv->sigma * xv->kappa * q1);
  double Gc = t * t + Ga * Ga + Gb * Gb;
  return qL1 * qR1 + qL2 * qR2 + Gc * qL3 * qR3 + Ga * (qL1 * qR3 + qL3 * qR1) + Gb * (qL2 * qR3 + qL3 * qR2);
}

static double axisNB_gij_dq(double qL1, double qL2, double qL3, double q1, double q2, double qR1, double qR2,
                            double qR3, double v1, double v2, double v3, const double *T, const double *N,
                            const double *B, const double *Np, const double *Bp, const double *Tp, const double *Npp,
                            const double *Bpp, double NpN, double NpB, double BpN, double BpB) {
  double Tq[3], Tq_p[3];
  tq3(T, Np, Bp, q1, q2, Tq);
  double TqNp = dot3(Tq, Np), TqBp = dot3(Tq, Bp);
  for (int i = 0; i < 3; i++) Tq_p[i] = Tp[i] + q1 * Npp[i] + q2 * Bpp[i];
  return 2.0 * (v3 * (NpN * (qL1 * qR1) + BpB * (qL2 * qR2)) + (v1 * TqNp + v2 * TqBp + v3 * dot3(Tq, Tq_p)) * (qL3 * qR3)) +
         v3 * (BpN + NpB) * (qL1 * qR2 + qL2 * qR1) +
         (v1 * NpN + v2 * BpN + v3 * (TqNp + dot3(N, Tq_p))) * (qL1 * qR3 + qL3 * qR1) +
         (v1 * NpB + v2 * BpB + v3 * (TqBp + dot3(B, Tq_p))) * (qL2 * qR3 + qL3 * qR2);
}

/* Frenet dG/dq contracted (eval_gij_dq / _aux have the same expression) */
static double frenet_gij_dq(double qL1, double qL2, double qL3, double q1, double q2, double qR1, double qR2,
                            double qR3, double v1, double v2, double v3, double lp, double tau, double kappa,
                            double sigma, double lp_p, double tau_p, double kappa_p) {
  double s = 1.0 - sigma * kappa * q1, r2 = q1 * q1 + q2 * q2, lp2 = lp * lp, t2 = tau * tau;
  return -((lp * tau * v2 + (lp_p * tau + lp * tau_p) * q2 * v3) * (qL1 * qR3 + qL3 * qR1)) +
         (lp * tau * v1 + (lp_p * tau + lp * tau_p) * q1 * v3) * (qL2 * qR3 + qL3 * qR2) +
         2.0 * (qL3 * qR3) *
             (lp2 * (v1 * ((t2 + kappa * kappa) * q1 - sigma * kappa) + v2 * t2 * q2) +
              v3 * (lp_p * lp * (s * s + t2 * r2) + lp2 * (s * (-(sigma * kappa_p * q1)) + tau * tau_p * r2)));
}

double gvec_hmap_eval_gij_dq(const gvec_hmap *h, const double qL[3], const double qG[3], const double qR[3],
                             const double qv[3]) {
  double q1 = qG[0], q2 = qG[1], zeta = qG[2];
  if (h->which_hmap == 1) return RZ_eval_gij_dq(qL, qG, qR, qv);
  if (h->which_hmap == 21) {
    double X0[3], T[3], N[3], B[3], Np[3], Bp[3], Tp[3], Npp[3], Bpp[3];
    gvec_hmap_axisNB_eval_TNB(h, zeta, X0, T, N, B, Np, Bp, Tp, Npp, Bpp);
    double NpN = dot3(Np, N), BpN = dot3(Bp, N), NpB = dot3(Np, B), BpB = dot3(Bp, B);
    return axisNB_gij_dq(qL[0], qL[1], qL[2], q1, q2, qR[0], qR[1], qR[2], qv[0], qv[1], qv[2], T, N, B, Np, Bp, Tp,
                         Npp, Bpp, NpN, NpB, BpN, BpB);
  }
  frenet_pt p;
  frenet_point(h, zeta, 2, &p);
  return frenet_gij_dq(qL[0], qL[1], qL[2], q1, q2, qR[0], qR[1], qR[2], qv[0], qv[1], qv[2], p.lp, p.tau, p.kappa,
                       p.sigma, p.lp_p, p.tau_p, p.kappa_p);
}

double gvec_hmap_eval_gij_dq_aux(const gvec_hmap *h, double qL1, double qL2, double qL3, double q1, double q2,
                                 double qR1, double qR2, double qR3, double q1v, double q2v, double q3v,
                                 const gvec_hmap_aux *xv) {
  if (h->which_hmap == 1) {
    const double qL[3] = {qL1, qL2, qL3}, qG[3] = {q1, q2, xv->zeta}, qR[3] = {qR1, qR2, qR3}, qv[3] = {q1v, q2v, q3v};
    return RZ_eval_gij_dq(qL, qG, qR, qv);
  }
  if (h->which_hmap == 21)
    return axisNB_gij_dq(qL1, qL2, qL3, q1, q2, qR1, qR2, qR3, q1v, q2v, q3v, xv->T, xv->N, xv->B, xv->Np, xv->Bp,
                         xv->Tp, xv->Npp, xv->Bpp, xv->NpN, xv->NpB, xv->BpN, xv->BpB);
  return frenet_gij_dq(qL1, qL2, qL3, q1, q2, qR1, qR2, qR3, q1v, q2v, q3v, xv->lp, xv->tau, xv->kappa, xv->sigma,
                       xv->lp_p, xv->tau_p, xv->kappa_p);
}
