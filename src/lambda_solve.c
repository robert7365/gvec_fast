#include "lambda_solve.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "linalg.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

int gvec_n_warnings_occured = 0;

void gvec_lambda_solve(double spos_in, const gvec_hmap *h, const gvec_hmap_aux *hmap_xv, const gvec_base *X1_base,
                       const gvec_base *X2_base, const gvec_fbase *LA_fbase, const double *X1, const double *X2,
                       double *LA_s, double phiPrime_s, double chiPrime_s) {
  double spos = fmin(1.0 - 1.0e-12, fmax(1.0e-04, spos_in));
  int mn_IP = X1_base->f.mn_IP;
  if (X2_base->f.mn_IP != mn_IP) GVEC_ABORT(NULL, "X2 mn_IP /= X1 mn_IP");
  if (LA_fbase->mn_IP != mn_IP) GVEC_ABORT(NULL, "LA mn_IP /= X1 mn_IP");
  int m1 = X1_base->f.modes, m2 = X2_base->f.modes, nB1 = X1_base->s.nBase, nB2 = X2_base->s.nBase;
  double *X1s = gvec_malloc(sizeof(double) * 2 * (size_t)(m1 + m2)), *X1ds = X1s + m1, *X2s = X1ds + m1, *X2ds = X2s + m2;
  for (int i = 0; i < m1; i++) {
    X1s[i] = gvec_sbase_evalDOF_s(&X1_base->s, spos, 0, X1 + (size_t)nB1 * i);
    X1ds[i] = gvec_sbase_evalDOF_s(&X1_base->s, spos, DERIV_S, X1 + (size_t)nB1 * i);
  }
  for (int i = 0; i < m2; i++) {
    X2s[i] = gvec_sbase_evalDOF_s(&X2_base->s, spos, 0, X2 + (size_t)nB2 * i);
    X2ds[i] = gvec_sbase_evalDOF_s(&X2_base->s, spos, DERIV_S, X2 + (size_t)nB2 * i);
  }
  double *w = gvec_malloc(sizeof(double) * 12 * (size_t)mn_IP);
  double *X1_IP = w, *dX1ds = w + mn_IP, *dX1dt = w + 2 * mn_IP, *dX1dz = w + 3 * mn_IP;
  double *X2_IP = w + 4 * mn_IP, *dX2ds = w + 5 * mn_IP, *dX2dt = w + 6 * mn_IP, *dX2dz = w + 7 * mn_IP;
  double *detJ = w + 8 * mn_IP, *gtt = w + 9 * mn_IP, *gtz = w + 10 * mn_IP, *gzz = w + 11 * mn_IP;
  gvec_fbase_evalDOF_IP(&X1_base->f, 0, X1s, X1_IP);
  gvec_fbase_evalDOF_IP(&X1_base->f, 0, X1ds, dX1ds);
  gvec_fbase_evalDOF_IP(&X1_base->f, DERIV_THET, X1s, dX1dt);
  gvec_fbase_evalDOF_IP(&X1_base->f, DERIV_ZETA, X1s, dX1dz);
  gvec_fbase_evalDOF_IP(&X2_base->f, 0, X2s, X2_IP);
  gvec_fbase_evalDOF_IP(&X2_base->f, 0, X2ds, dX2ds);
  gvec_fbase_evalDOF_IP(&X2_base->f, DERIV_THET, X2s, dX2dt);
  gvec_fbase_evalDOF_IP(&X2_base->f, DERIV_ZETA, X2s, dX2dz);
  for (int i = 0; i < mn_IP; i++)
    detJ[i] = (dX1ds[i] * dX2dt[i] - dX1dt[i] * dX2ds[i]) * gvec_hmap_eval_Jh_aux(h, X1_IP[i], X2_IP[i], &hmap_xv[i]);
  int imin = 0, imax = 0;
  for (int i = 1; i < mn_IP; i++) {
    if (detJ[i] < detJ[imin]) imin = i; /* MINLOC: first occurrence */
    if (detJ[i] > detJ[imax]) imax = i;
  }
  if (detJ[imin] < 1.0e-12) {
    gvec_n_warnings_occured++;
    char a[16], b[16], c[16], d[16], e[16];
    fprintf(gvec_out, "    WARNING %s : min(J)= %s at s= %s theta= %s zeta= %s\n", ffmt_I(a, 8, gvec_n_warnings_occured),
            ffmt_E(b, 11, 3, detJ[imin]), ffmt_E(c, 11, 3, spos), ffmt_E(d, 11, 3, X1_base->f.x_IP[2 * imin]),
            ffmt_E(e, 11, 3, X1_base->f.x_IP[2 * imin + 1]));
    fprintf(gvec_out, "                         ...max(J)= %s at s= %s theta= %s zeta= %s\n", ffmt_E(b, 11, 3, detJ[imax]),
            ffmt_E(c, 11, 3, spos), ffmt_E(d, 11, 3, X1_base->f.x_IP[2 * imax]), ffmt_E(e, 11, 3, X1_base->f.x_IP[2 * imax + 1]));
  }
  for (int i = 0; i < mn_IP; i++) {
    const gvec_hmap_aux *xv = &hmap_xv[i];
    gtt[i] = gvec_hmap_eval_gij_aux(h, dX1dt[i], dX2dt[i], 0.0, X1_IP[i], X2_IP[i], dX1dt[i], dX2dt[i], 0.0, xv) / detJ[i];
    gtz[i] = gvec_hmap_eval_gij_aux(h, dX1dt[i], dX2dt[i], 0.0, X1_IP[i], X2_IP[i], dX1dz[i], dX2dz[i], 1.0, xv) / detJ[i];
    gzz[i] = gvec_hmap_eval_gij_aux(h, dX1dz[i], dX2dz[i], 1.0, X1_IP[i], X2_IP[i], dX1dz[i], dX2dz[i], 1.0, xv) / detJ[i];
  }
  gvec_lambda_setup_and_solve(LA_fbase, phiPrime_s, chiPrime_s, gtt, gtz, gzz, LA_s);
  free(w);
  free(X1s);
}

void gvec_lambda_setup_and_solve(const gvec_fbase *f, double phiPrime_s, double chiPrime_s, const double *gam_tt,
                                 const double *gam_tz, const double *gam_zz, double *LA_s) {
  int nm = f->modes, mn_IP = f->mn_IP;
  double *A = gvec_malloc(sizeof(double) * (size_t)nm * nm), *RHS = gvec_malloc(sizeof(double) * (size_t)nm);
  double *sAdiag = gvec_malloc(sizeof(double) * (size_t)nm);
  for (int i = 0; i < nm; i++) {
    int m = f->Xmn[2 * i], n = f->Xmn[2 * i + 1];
    sAdiag[i] = 1.0 / (fmax(1.0, (double)(m * m + n * n)) * (double)mn_IP);
  }
  /* The modes are processed in blocks of LA_NB: t and z of one mode are computed by the same loops as before (so the
   * compiler contracts them identically), copied into row-stacked block arrays, and the projections of the whole block
   * are done by one batched call per derivative (gvec_fbase_projectIPtoDOF_batch, bit-identical per column to the
   * single call). Only block-sized arrays are allocated, not two (mn_IP, modes) arrays per surface. */
  int nyq1 = f->mn_nyq[0], nyq2 = f->mn_nyq[1];
  /* block size measured 27 Dec 2026 (lr_fixiota def/one, hr_conv edge/nore, 1 thread): 2 is fastest on both;
   * 8 makes hr_conv edge 1.8x slower (the row-stacked input no longer fits the cache) */
  enum { LA_NB = 2 };
  double *t = gvec_malloc(sizeof(double) * (size_t)mn_IP), *z = gvec_malloc(sizeof(double) * (size_t)mn_IP);
  double *Tb = gvec_malloc(sizeof(double) * (size_t)mn_IP * LA_NB), *Zb = gvec_malloc(sizeof(double) * (size_t)mn_IP * LA_NB);
  double *work = gvec_malloc(sizeof(double) * gvec_fbase_project_batch_work(f, LA_NB));
  for (int j0 = 0; j0 < nm; j0 += LA_NB) {
    int nb = nm - j0 < LA_NB ? nm - j0 : LA_NB, mb = nyq1 * nb;
    for (int b = 0; b < nb; b++) {
      int i = j0 + b;
      const double *bt = f->base_dthet_IP + (size_t)mn_IP * i, *bz = f->base_dzeta_IP + (size_t)mn_IP * i;
      for (int k = 0; k < mn_IP; k++) t[k] = gam_tz[k] * bt[k] - gam_tt[k] * bz[k];
      for (int k = 0; k < mn_IP; k++) z[k] = gam_zz[k] * bt[k] - gam_tz[k] * bz[k];
      if (f->zero_odd_even[i] != MN_ZERO) {
        double st = 0.0, sz = 0.0;
        for (int k = 0; k < mn_IP; k++) st = st + t[k];
        for (int k = 0; k < mn_IP; k++) sz = sz + z[k];
        RHS[i] = (chiPrime_s * st + phiPrime_s * sz) * sAdiag[i];
      } else {
        RHS[i] = 0.0;
      }
      /* point k = ii + nyq1*l of mode b -> row ii + nyq1*b, column l */
      for (int l = 0; l < nyq2; l++) {
        memcpy(Tb + (size_t)nyq1 * b + (size_t)mb * l, t + (size_t)nyq1 * l, sizeof(double) * (size_t)nyq1);
        memcpy(Zb + (size_t)nyq1 * b + (size_t)mb * l, z + (size_t)nyq1 * l, sizeof(double) * (size_t)nyq1);
      }
    }
    double *Ab = A + (size_t)nm * j0;
    gvec_fbase_projectIPtoDOF_batch(f, nb, 0, phiPrime_s, DERIV_ZETA, Tb, Ab, nm, work);
    gvec_fbase_projectIPtoDOF_batch(f, nb, 1, -phiPrime_s, DERIV_THET, Zb, Ab, nm, work);
    for (int b = 0; b < nb; b++) {
      int j = j0 + b;
      double *Aj = A + (size_t)nm * j;
      if (f->zero_odd_even[j] != MN_ZERO) {
        for (int i = 0; i < nm; i++) Aj[i] = Aj[i] * sAdiag[i];
      } else {
        for (int i = 0; i < nm; i++) Aj[i] = 0.0;
        Aj[j] = 1.0;
      }
    }
  }
  la_solve(nm, A, 1, RHS, LA_s);
  free(A); free(RHS); free(sAdiag); free(t); free(z); free(Tb); free(Zb); free(work);
}
