/* Boozer transform, see sfl_boozer.h. Every expression is written in the order of the Fortran source so that the
 * compiler fuses the same multiply-adds (-ffp-contract=fast, as the Fortran build); places where the Fortran builtins
 * (DOT_PRODUCT, MATMUL) are compiled differently are marked and were checked against the reference build.
 * The OpenMP loops of the Fortran are independent per point except the Itor/Ipol reduction, which is sequential here
 * (identical to the Fortran with one thread). */
#include "sfl_boozer.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "lambda_solve.h"
#include "profiles.h"
#include "vecmath.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double PI_ = 3.14159265358979323846264338327950288; /* ACOS(-1.0_wp) */

/* sin_cos_map(sin_cos) */
static const char *sin_cos_str(int sc) { return sc == FB_SIN ? "_sin_" : (sc == FB_COS ? "_cos_" : "_sincos_"); }

/* ------------------------------------------------------------------------------------------------ new / free */
gvec_sfl_boozer *gvec_sfl_boozer_new(const int mn_max[2], const int mn_nyq[2], int nfp, const char *sin_cos,
                                     const gvec_hmap *hmap, int nrho, const double *rho_pos, const double *iota,
                                     const double *phiPrime, int relambda) {
  fprintf(gvec_out, "NEW sfl_boozer\n");
  gvec_sfl_boozer *sf = gvec_calloc(1, sizeof *sf);
  sf->nrho = nrho;
  sf->rho_pos = gvec_malloc(sizeof(double) * (size_t)nrho);
  sf->iota = gvec_malloc(sizeof(double) * (size_t)nrho);
  sf->phiPrime = gvec_malloc(sizeof(double) * (size_t)nrho);
  memcpy(sf->rho_pos, rho_pos, sizeof(double) * (size_t)nrho);
  for (int i = 0; i < nrho; i++)
    if ((sf->rho_pos[i] < 1.0e-4) || (sf->rho_pos[i] > 1.0)) {
      free(sf->rho_pos); free(sf->iota); free(sf->phiPrime); free(sf);
      GVEC_ABORT("InvalidParameterError", "sfl_boozer_new: rho_pos must be >=1e-4 and <=1.0");
    }
  memcpy(sf->iota, iota, sizeof(double) * (size_t)nrho);
  memcpy(sf->phiPrime, phiPrime, sizeof(double) * (size_t)nrho);
  sf->relambda = relambda;
  gvec_fbase_init_cached(&sf->nu_fbase, mn_max, mn_nyq, nfp, sin_cos, 1);
  sf->hmap = hmap;
  int mn_IP = sf->nu_fbase.mn_IP;
  double *zeta = gvec_malloc(sizeof(double) * (size_t)mn_IP);
  for (int i = 0; i < mn_IP; i++) zeta[i] = sf->nu_fbase.x_IP[2 * (size_t)i + 1]; /* x_IP(2,:) */
  sf->hmap_xv = gvec_malloc(sizeof(gvec_hmap_aux) * (size_t)mn_IP);
  gvec_hmap_new_auxvar(hmap, mn_IP, zeta, 1, sf->hmap_xv);
  free(zeta);
  size_t n = (size_t)sf->nu_fbase.modes * (size_t)nrho;
  sf->lambda = gvec_calloc(n ? n : 1, sizeof(double));
  sf->nu = gvec_calloc(n ? n : 1, sizeof(double));
  sf->initialized = 1;
  fprintf(gvec_out, "... DONE.\n");
  return sf;
}

void gvec_sfl_boozer_free(gvec_sfl_boozer *sf) {
  if (!sf) return;
  fprintf(gvec_out, "FREE sfl_boozer\n");
  free(sf->rho_pos); free(sf->iota); free(sf->phiPrime); free(sf->lambda); free(sf->nu); free(sf->hmap_xv);
  gvec_fbase_free(&sf->nu_fbase);
  sf->initialized = 0;
  fprintf(gvec_out, "... DONE.\n");
  free(sf);
}

/* ------------------------------------------------------------------------------------------------ Get_Boozer_sinterp */
void gvec_sfl_boozer_get(gvec_sfl_boozer *sf, const gvec_base *X1_base, const gvec_base *X2_base,
                         const gvec_base *LA_base, const double *X1_in, const double *X2_in, const double *LA_in) {
  int nfp = X1_base->f.nfp;
  if (nfp != sf->nu_fbase.nfp) GVEC_ABORT(NULL, "GET BOOZER ANGLE TRANSFORM,  sf%%nu_fbase%%nfp not the same as in X1");
  int mn_max[2] = {sf->nu_fbase.mn_max[0], sf->nu_fbase.mn_max[1]};
  int mn_nyq[2] = {sf->nu_fbase.mn_nyq[0], sf->nu_fbase.mn_nyq[1]};
  {
    char b0[16], b1[16], b2[16], b3[16], b4[16], b5[16], b6[16];
    fprintf(gvec_out, "GET BOOZER ANGLE TRANSFORM (%s LAMBDA!), nfp=%s, mn_max_in=%s%s, mn_max_out=%s%s, mn_int=%s%s\n",
            sf->relambda ? "RECOMPUTE      " : "USE EQUILIBRIUM", ffmt_I(b0, 4, nfp), ffmt_I(b1, 6, LA_base->f.mn_max[0]),
            ffmt_I(b2, 6, LA_base->f.mn_max[1]), ffmt_I(b3, 6, mn_max[0]), ffmt_I(b4, 6, mn_max[1]), ffmt_I(b5, 6, mn_nyq[0]),
            ffmt_I(b6, 6, mn_nyq[1]));
  }

  int mn_IP = sf->nu_fbase.mn_IP, modes = sf->nu_fbase.modes, nrho = sf->nrho;
  double dthet_dzeta = sf->nu_fbase.d_thet * sf->nu_fbase.d_zeta;
  int m1 = X1_base->f.modes, m2 = X2_base->f.modes, mLA = LA_base->f.modes;
  gvec_fbase X1_nyq, X2_nyq, LA_nyq;
  /* cached: the same bases come back for every get_boozer call with this resolution (gvec_fbase_init_cached) */
  gvec_fbase_init_cached(&X1_nyq, X1_base->f.mn_max, mn_nyq, X1_base->f.nfp, sin_cos_str(X1_base->f.sin_cos), X1_base->f.exclude_mn_zero);
  gvec_fbase_init_cached(&X2_nyq, X2_base->f.mn_max, mn_nyq, X2_base->f.nfp, sin_cos_str(X2_base->f.sin_cos), X2_base->f.exclude_mn_zero);
  double *LA_s = NULL;
  if (!sf->relambda) {
    gvec_fbase_init_cached(&LA_nyq, LA_base->f.mn_max, mn_nyq, LA_base->f.nfp, sin_cos_str(LA_base->f.sin_cos), LA_base->f.exclude_mn_zero);
    LA_s = gvec_malloc(sizeof(double) * (size_t)mLA * (size_t)nrho);
  }
  size_t nip = (size_t)mn_IP;
  double *w = gvec_malloc(sizeof(double) * (size_t)(m1 * 2 + m2 * 2) + sizeof(double) * nip * 22 + sizeof(double) * (size_t)modes * 2);
  double *X1_s = w, *dX1ds_s = X1_s + m1, *X2_s = dX1ds_s + m1, *dX2ds_s = X2_s + m2;
  double *nu_m = dX2ds_s + m2, *nu_n = nu_m + modes;
  double *Bcov_thet = nu_n + modes, *Bcov_zeta = Bcov_thet + nip, *dLAdthet = Bcov_zeta + nip, *dLAdzeta = dLAdthet + nip;
  double *LA_IP = dLAdzeta + nip, *fm_IP = LA_IP + nip, *fn_IP = fm_IP + nip, *gam_tt = fn_IP + nip, *gam_tz = gam_tt + nip,
         *gam_zz = gam_tz + nip;
  double *X1_IP = gam_zz + nip, *dX1ds_IP = X1_IP + nip, *dX1dthet = dX1ds_IP + nip, *dX1dzeta = dX1dthet + nip;
  double *X2_IP = dX1dzeta + nip, *dX2ds_IP = X2_IP + nip, *dX2dthet = dX2ds_IP + nip, *dX2dzeta = dX2dthet + nip;
  memset(nu_m, 0, sizeof(double) * (size_t)modes * 2);

  gvec_progress_bar(0, nrho);
  for (int irho = 0; irho < nrho; irho++) {
    double spos = sf->rho_pos[irho];
    double dPhids_int = sf->phiPrime[irho];
    double iota_int = sf->iota[irho];
    double dChids_int = dPhids_int * iota_int;

    gvec_sbase_evalDOF2D_s(&X1_base->s, spos, m1, 0, X1_in, X1_s);
    gvec_sbase_evalDOF2D_s(&X1_base->s, spos, m1, DERIV_S, X1_in, dX1ds_s);
    gvec_sbase_evalDOF2D_s(&X2_base->s, spos, m2, 0, X2_in, X2_s);
    gvec_sbase_evalDOF2D_s(&X2_base->s, spos, m2, DERIV_S, X2_in, dX2ds_s);
    if (!sf->relambda) gvec_sbase_evalDOF2D_s(&LA_base->s, spos, mLA, 0, LA_in, LA_s + (size_t)mLA * irho);

    gvec_fbase_evalDOF_IP(&X1_nyq, 0, X1_s, X1_IP);
    gvec_fbase_evalDOF_IP(&X1_nyq, 0, dX1ds_s, dX1ds_IP);
    gvec_fbase_evalDOF_IP(&X1_nyq, DERIV_THET, X1_s, dX1dthet);
    gvec_fbase_evalDOF_IP(&X1_nyq, DERIV_ZETA, X1_s, dX1dzeta);
    gvec_fbase_evalDOF_IP(&X2_nyq, 0, X2_s, X2_IP);
    gvec_fbase_evalDOF_IP(&X2_nyq, 0, dX2ds_s, dX2ds_IP);
    gvec_fbase_evalDOF_IP(&X2_nyq, DERIV_THET, X2_s, dX2dthet);
    gvec_fbase_evalDOF_IP(&X2_nyq, DERIV_ZETA, X2_s, dX2dzeta);

    for (int i = 0; i < mn_IP; i++) {
      const gvec_hmap_aux *xv = &sf->hmap_xv[i];
      double detJ = (dX1ds_IP[i] * dX2dthet[i] - dX2ds_IP[i] * dX1dthet[i]) *
                    gvec_hmap_eval_Jh_aux(sf->hmap, X1_IP[i], X2_IP[i], xv); /* Jp*Jh */
      gam_tt[i] = gvec_hmap_eval_gij_aux(sf->hmap, dX1dthet[i], dX2dthet[i], 0.0, X1_IP[i], X2_IP[i], dX1dthet[i], dX2dthet[i], 0.0, xv) / detJ;
      gam_tz[i] = gvec_hmap_eval_gij_aux(sf->hmap, dX1dthet[i], dX2dthet[i], 0.0, X1_IP[i], X2_IP[i], dX1dzeta[i], dX2dzeta[i], 1.0, xv) / detJ;
      gam_zz[i] = gvec_hmap_eval_gij_aux(sf->hmap, dX1dzeta[i], dX2dzeta[i], 1.0, X1_IP[i], X2_IP[i], dX1dzeta[i], dX2dzeta[i], 1.0, xv) / detJ;
    }

    if (sf->relambda) {
      double *lam = sf->lambda + (size_t)modes * irho;
      gvec_lambda_setup_and_solve(&sf->nu_fbase, dPhids_int, dChids_int, gam_tt, gam_tz, gam_zz, lam);
      gvec_fbase_evalDOF_IP(&sf->nu_fbase, 0, lam, LA_IP);
      gvec_fbase_evalDOF_IP(&sf->nu_fbase, DERIV_THET, lam, dLAdthet);
      gvec_fbase_evalDOF_IP(&sf->nu_fbase, DERIV_ZETA, lam, dLAdzeta);
    } else {
      const double *las = LA_s + (size_t)mLA * irho;
      gvec_fbase_evalDOF_IP(&LA_nyq, 0, las, LA_IP);
      gvec_fbase_evalDOF_IP(&LA_nyq, DERIV_THET, las, dLAdthet);
      gvec_fbase_evalDOF_IP(&LA_nyq, DERIV_ZETA, las, dLAdzeta);
    }

    double Itor = 0.0, Ipol = 0.0;
    for (int i = 0; i < mn_IP; i++) {
      double b_thet = dChids_int - dPhids_int * dLAdzeta[i];
      double b_zeta = dPhids_int * (1.0 + dLAdthet[i]);
      Bcov_thet[i] = (gam_tt[i] * b_thet + gam_tz[i] * b_zeta);
      Bcov_zeta[i] = (gam_tz[i] * b_thet + gam_zz[i] * b_zeta);
      Itor = Itor + Bcov_thet[i];
      Ipol = Ipol + Bcov_zeta[i];
    }
    Itor = (Itor / (double)mn_IP);
    Ipol = (Ipol / (double)mn_IP);

    double stmp = 1.0 / (Itor * iota_int + Ipol);
    for (int i = 0; i < mn_IP; i++) fm_IP[i] = (Bcov_thet[i] - Itor - Itor * dLAdthet[i]) * stmp;
    gvec_fbase_projectIPtoDOF(&sf->nu_fbase, 0, 1.0, DERIV_THET, fm_IP, nu_m);
    if (sf->nu_fbase.mn_max[1] > 0) { /* 3D case */
      for (int i = 0; i < mn_IP; i++) fn_IP[i] = (Bcov_zeta[i] - Ipol - Itor * dLAdzeta[i]) * stmp;
      gvec_fbase_projectIPtoDOF(&sf->nu_fbase, 0, 1.0, DERIV_ZETA, fn_IP, nu_n);
    }
    for (int iMode = 0; iMode < modes; iMode++) {
      int m = sf->nu_fbase.Xmn[2 * iMode], n = sf->nu_fbase.Xmn[2 * iMode + 1];
      if (m != 0) nu_m[iMode] = nu_m[iMode] * (dthet_dzeta * sf->nu_fbase.snorm_base[iMode]) / (double)(m * m);
      if (n != 0) nu_n[iMode] = nu_n[iMode] * (dthet_dzeta * sf->nu_fbase.snorm_base[iMode]) / (double)(n * n);
      sf->nu[iMode + (size_t)modes * irho] = (n == 0) ? nu_m[iMode] : nu_n[iMode];
    }
    gvec_progress_bar(irho + 1, nrho);
  }
  gvec_fbase_free(&X1_nyq);
  gvec_fbase_free(&X2_nyq);
  if (!sf->relambda) {
    gvec_fbase_change_base(&sf->nu_fbase, &LA_nyq, 2, nrho, LA_s, sf->lambda); /* save lambda to the structure */
    gvec_fbase_free(&LA_nyq);
    free(LA_s);
  }
  free(w);
  fprintf(gvec_out, "...DONE.\n");
}

/* ------------------------------------------------------------------------------------------------ angles */
typedef struct {
  const gvec_fbase *fb;
  const double *A, *B;
  double x0[2];
} booz_fobj;

static double fdot(int n, const double *a, const double *b) { return gvec_fdot(n, a, 1, b, 1); }

/* get_booz_newton_FR */
static void booz_FR(const booz_fobj *o, const double x[2], double *base_x, double FF[2]) {
  gvec_fbase_eval_xn(o->fb, 0, 1, x, base_x);
  FF[0] = x[0] - o->x0[0] + fdot(o->fb->modes, base_x, o->A);
  FF[1] = x[1] - o->x0[1] + fdot(o->fb->modes, base_x, o->B);
}

/* get_booz_newton_dFR: dFF(2,2), column-major dFF[i + 2*j] */
static void booz_dFR(const booz_fobj *o, const double x[2], double *bt, double *bz, double dFF[4]) {
  gvec_fbase_eval_xn(o->fb, DERIV_THET, 1, x, bt);
  gvec_fbase_eval_xn(o->fb, DERIV_ZETA, 1, x, bz);
  int n = o->fb->modes;
  dFF[0 + 2 * 0] = 1.0 + fdot(n, bt, o->A);
  dFF[0 + 2 * 1] = fdot(n, bz, o->A);
  dFF[1 + 2 * 0] = fdot(n, bt, o->B);
  dFF[1 + 2 * 1] = 1.0 + fdot(n, bz, o->B);
}

/* NewtonRoot2D (src/globals/newton.F90) for the Boozer target function */
static void newton_root2d(double tol, const double a[2], const double b[2], const double maxstep[2], const double xin[2],
                          const booz_fobj *fobj, double xout[2]) {
  double x[2] = {xin[0], xin[1]}, dx[2] = {0.0, 0.0};
  double *work = gvec_malloc(sizeof(double) * 2 * (size_t)fobj->fb->modes);
  double *w2 = work + fobj->fb->modes;
  int converged = 0;
  for (int iter = 1; iter <= 50; iter++) {
    double Jac[4], F[2], JacInv[4];
    booz_dFR(fobj, x, work, w2, Jac);
    /* gfortran (objdump of newton.F90.o): vmulsd J21*J12, then vfmsub231sd J11*J22 - that product */
    double p21 = Jac[1 + 2 * 0] * Jac[0 + 2 * 1];
    GVEC_NOFUSE(p21);
    double det_Jac = fma(Jac[0 + 2 * 0], Jac[1 + 2 * 1], -p21);
    if (det_Jac < 1.0e-12) { free(work); GVEC_ABORT(NULL, "det Jacobian<=0 in NewtonRoot2d"); }
    JacInv[0 + 2 * 0] = Jac[1 + 2 * 1];
    JacInv[0 + 2 * 1] = -Jac[0 + 2 * 1];
    JacInv[1 + 2 * 0] = -Jac[1 + 2 * 0];
    JacInv[1 + 2 * 1] = Jac[0 + 2 * 0];
    for (int k = 0; k < 4; k++) JacInv[k] = JacInv[k] / det_Jac;
    booz_FR(fobj, x, work, F);
    /* -MATMUL(JacInv,F): per component vfmadd (JacInv(i,1)*F(1) rounded, then fused with JacInv(i,2)*F(2)), negated */
    for (int i = 0; i < 2; i++) {
      double p = JacInv[i + 2 * 0] * F[0];
      GVEC_NOFUSE(p);
      dx[i] = -fma(JacInv[i + 2 * 1], F[1], p);
    }
    for (int i = 0; i < 2; i++) { /* respect bounds */
      double t = b[i] - x[i];
      double u = (dx[i] < t) ? dx[i] : t;
      double l = -(x[i] - a[i]);
      dx[i] = (u > l) ? u : l;
    }
    for (int i = 0; i < 2; i++)
      if (fabs(dx[i]) > maxstep[i]) dx[i] = dx[i] / fabs(dx[i]) * maxstep[i];
    x[0] = x[0] + dx[0];
    x[1] = x[1] + dx[1];
    double q0 = dx[0] * dx[0];
    GVEC_NOFUSE(q0);
    converged = (sqrt(fma(dx[1], dx[1], q0)) < tol) && (x[0] > a[0]) && (x[1] > a[1]) && (x[0] < b[0]) && (x[1] < b[1]);
    if (converged) break;
  }
  xout[0] = x[0];
  xout[1] = x[1];
  if (!converged) {
    double F[2];
    booz_FR(fobj, x, work, F);
    fprintf(gvec_out, " Newton abs(dx)<tol %s%s%s F(x)%s%s\n", gvec_fmt_list_real(fabs(dx[0])), gvec_fmt_list_real(fabs(dx[1])),
            gvec_fmt_list_real(tol), gvec_fmt_list_real(F[0]), gvec_fmt_list_real(F[1]));
    free(work);
    GVEC_ABORT(NULL, "NewtonRoot2D not converged");
  }
  free(work);
}

void gvec_find_boozer_angles(int nrho, const double *iota, const gvec_fbase *fbase, const double *LA_in,
                             const double *nu_in, int tz_dim, const double *tz_boozer, double *out) {
  char a[16], b[16];
  fprintf(gvec_out, "Find boozer angles via 2D Newton on  nrho=%s times ntheta_zeta= %s  points\n", ffmt_I(a, 8, nrho), ffmt_I(b, 8, tz_dim));
  int modes = fbase->modes;
  double bounds[2] = {PI_, PI_ / (double)fbase->nfp};
  double maxstep[2] = {0.1 * bounds[0], 0.1 * bounds[1]};
  double *Gt = gvec_malloc(sizeof(double) * (size_t)(modes ? modes : 1));
  gvec_progress_bar(0, nrho);
  for (int irho = 0; irho < nrho; irho++) {
    const double *la = LA_in + (size_t)modes * irho, *nu = nu_in + (size_t)modes * irho;
    for (int i = 0; i < modes; i++) Gt[i] = la[i] + iota[irho] * nu[i];
    booz_fobj fobj = {fbase, Gt, nu, {0.0, 0.0}};
    for (int j = 0; j < tz_dim; j++) {
      const double *x0 = tz_boozer + 2 * (size_t)j;
      double lo[2] = {x0[0] - bounds[0], x0[1] - bounds[1]}, hi[2] = {x0[0] + bounds[0], x0[1] + bounds[1]};
      fobj.x0[0] = x0[0];
      fobj.x0[1] = x0[1];
      newton_root2d(1.0e-12, lo, hi, maxstep, x0, &fobj, out + 2 * ((size_t)j + (size_t)tz_dim * irho));
    }
    gvec_progress_bar(irho + 1, nrho);
  }
  free(Gt);
  fprintf(gvec_out, "...DONE.\n");
}

void gvec_sfl_boozer_find_angles(const gvec_sfl_boozer *sf, int tz_dim, const double *tz_boozer, double *out) {
  gvec_find_boozer_angles(sf->nrho, sf->iota, &sf->nu_fbase, sf->lambda, sf->nu, tz_dim, tz_boozer, out);
}

void gvec_sfl_boozer_find_angles_irho(const gvec_sfl_boozer *sf, int irho, int tz_dim, const double *tz_boozer, double *out) {
  size_t o = (size_t)sf->nu_fbase.modes * (size_t)(irho - 1);
  gvec_find_boozer_angles(1, sf->iota + (irho - 1), &sf->nu_fbase, sf->lambda + o, sf->nu + o, tz_dim, tz_boozer, out);
}

/* ------------------------------------------------------------------------------------------------ evaluate */
void gvec_sfl_boozer_eval_tz_all(const gvec_sfl_boozer *sf, int n_s, int n_tz, const int *irho, const double *thetazeta,
                                 const char *qsel, double **out6) {
  const double *dofs;
  if (qsel[0] == 'L' && qsel[1] == 'A') dofs = sf->lambda;
  else if (qsel[0] == 'N' && qsel[1] == 'U') dofs = sf->nu;
  else GVEC_ABORT(NULL, "ERROR: variable %.2s not recognized", qsel);
  static const int derivs[6] = {0, DERIV_THET, DERIV_ZETA, DERIV_THET_THET, DERIV_THET_ZETA, DERIV_ZETA_ZETA};
  size_t modes = (size_t)sf->nu_fbase.modes;
  double *y = gvec_malloc(sizeof(double) * (size_t)(n_tz > 0 ? n_tz : 1));
  for (int i = 0; i < n_s; i++) {
    const double *Q_dofs = dofs + modes * (size_t)(irho[i] + 1 - 1); /* Fortran: dofs(:, irho(i)+1) */
    for (int k = 0; k < 6; k++) {
      gvec_fbase_evalDOF_xn(&sf->nu_fbase, n_tz, thetazeta, derivs[k], Q_dofs, y);
      for (int j = 0; j < n_tz; j++) out6[k][i + (size_t)n_s * j] = y[j];
    }
  }
  free(y);
}

/* ------------------------------------------------------------------------------------------------ pygvec state */
gvec_sfl_boozer *gvec_st_init_boozer(const gvec_mhd3d *m, const int mn_max[2], const int mn_nyq[2], const char *sin_cos,
                                     int nrho, const double *rho_pos, int relambda) {
  double *iota = gvec_malloc(sizeof(double) * (size_t)(nrho > 0 ? nrho : 1)), *phiPrime = gvec_malloc(sizeof(double) * (size_t)(nrho > 0 ? nrho : 1));
  for (int i = 0; i < nrho; i++) {
    iota[i] = gvec_profile_eval_at_rho(&m->iota_profile, rho_pos[i], 0);
    phiPrime[i] = gvec_profile_eval_at_rho(&m->Phi_profile, rho_pos[i], 1);
  }
  gvec_sfl_boozer *sf = gvec_sfl_boozer_new(mn_max, mn_nyq, m->X1_base.f.nfp, sin_cos, &m->hmap, nrho, rho_pos, iota, phiPrime, relambda);
  free(iota); free(phiPrime);
  return sf;
}

void gvec_st_get_boozer(const gvec_mhd3d *m, const gvec_solvar *U, gvec_sfl_boozer *sf) {
  gvec_sfl_boozer_get(sf, &m->X1_base, &m->X2_base, &m->LA_base, U->X1, U->X2, U->LA);
}
