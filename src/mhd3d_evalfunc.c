/* Port of MODgvec_MHD3D_EvalFunc (src/functionals/mhd3d/mhd3d_evalfunc.F90, v1.5.1), serial.
 * Loops keep the Fortran structure and expression trees (same FMA contraction by gcc). SUM(expr(:)) over the
 * integration points is gfortran's in-order vectorized reduction: gvec_fdot(A,B) if expr = A*B, a plain sequential
 * sum if expr ends in an addition. MATMUL below the inline limit: fused accumulation over the inner index. */
#include "mhd3d.h"
#include "dump.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "lambda_solve.h"
#include "vecmath.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define IG(i, g) ((size_t)(i) + (size_t)m->mn_IP * (size_t)(g))

static double *alloc_ig(const gvec_mhd3d *m) { return gvec_calloc((size_t)m->mn_IP * (size_t)m->nGP, sizeof(double)); }

void gvec_mhd3d_evalfunc_init(gvec_mhd3d *m) {
  fprintf(gvec_out, "INIT MHD3D_EVALFUNC...\n");
  gvec_enter_subregion("init-MHD3D-evalfunc");
  const gvec_sbase *s = &m->X1_base.s;
  const gvec_fbase *f = &m->X1_base.f;
  m->nElems = s->grid->nElems;
  m->nGP = s->nGP;
  m->degGP = s->degGP;
  m->mn_IP = f->mn_IP;
  m->dthet_dzeta = f->d_thet * f->d_zeta;
  m->s_GP = gvec_malloc(sizeof(double) * (size_t)m->nGP);
  m->w_GP = gvec_malloc(sizeof(double) * (size_t)m->nGP);
  m->zeta_IP = gvec_malloc(sizeof(double) * (size_t)m->mn_IP);
  memcpy(m->s_GP, s->s_GP, sizeof(double) * (size_t)m->nGP);
  memcpy(m->w_GP, s->w_GP, sizeof(double) * (size_t)m->nGP);
  for (int i = 0; i < m->mn_IP; i++) m->zeta_IP[i] = f->x_IP[2 * i + 1];
  m->pres_GP = gvec_calloc((size_t)m->nGP, sizeof(double));
  m->chiPrime_GP = gvec_calloc((size_t)m->nGP, sizeof(double));
  m->phiPrime_GP = gvec_calloc((size_t)m->nGP, sizeof(double));
  m->phiPrime2_GP = gvec_calloc((size_t)m->nGP, sizeof(double));
  double **a[] = {&m->X1_IP_GP, &m->X2_IP_GP, &m->J_h, &m->J_p, &m->sJ_h, &m->sJ_p, &m->detJ, &m->sdetJ, &m->dX1_ds,
                  &m->dX2_ds, &m->dX1_dthet, &m->dX2_dthet, &m->dLA_dthet, &m->dX1_dzeta, &m->dX2_dzeta,
                  &m->dLA_dzeta, &m->b_thet, &m->b_zeta, &m->sJ_bcov_thet, &m->sJ_bcov_zeta, &m->bbcov_sJ, &m->g_tt,
                  &m->g_tz, &m->g_zz, &m->g_t1, &m->g_t2, &m->g_z1, &m->g_z2, &m->Jh_dq1, &m->Jh_dq2, &m->gtt_dq1,
                  &m->gtt_dq2, &m->gtz_dq1, &m->gtz_dq2, &m->gzz_dq1, &m->gzz_dq2, &m->Gh11, &m->Gh22};
  for (size_t k = 0; k < sizeof a / sizeof a[0]; k++) *a[k] = alloc_ig(m);
  if (m->PrecondType > 0) {
    m->D_buf = gvec_calloc((size_t)m->nGP * 13, sizeof(double));
    gvec_base *bs[3] = {&m->X1_base, &m->X2_base, &m->LA_base};
    gvec_banded **pc[3] = {&m->precond_X1, &m->precond_X2, &m->precond_LA};
    for (int v = 0; v < 3; v++) {
      int modes = bs[v]->f.modes;
      *pc[v] = gvec_calloc((size_t)modes, sizeof(gvec_banded));
      for (int i = 0; i < modes; i++) gvec_banded_init(&(*pc[v])[i], bs[v]->s.nBase, bs[v]->s.deg, bs[v]->s.deg);
    }
  }
  gvec_exit_subregion("init-MHD3D-evalfunc");
  fprintf(gvec_out, "... DONE\n");
  gvec_print_sep();
}

void gvec_mhd3d_init_profiles_GP(gvec_mhd3d *m) {
  for (int g = 0; g < m->nGP; g++) {
    m->chiPrime_GP[g] = gvec_profile_eval_at_rho(&m->chi_profile, m->s_GP[g], 1);
    m->pres_GP[g] = gvec_profile_eval_at_rho(&m->pres_profile, m->s_GP[g], 0);
    m->phiPrime_GP[g] = gvec_profile_eval_at_rho(&m->Phi_profile, m->s_GP[g], 1);
    m->phiPrime2_GP[g] = m->phiPrime_GP[g] * m->phiPrime_GP[g];
  }
}

static void jac_warning(const gvec_mhd3d *m) {
  int mn = m->mn_IP, nGP = m->nGP;
  size_t imin = 0, imax = 0, n = (size_t)mn * nGP;
  for (size_t k = 1; k < n; k++) {
    if (m->detJ[k] < m->detJ[imin]) imin = k;
    if (m->detJ[k] > m->detJ[imax]) imax = k;
  }
  gvec_n_warnings_occured++;
  char a[16], b[16], c[16], d[16], e[16];
  const double *x = m->X1_base.f.x_IP;
  fprintf(gvec_out, "    WARNING %s : min(J)= %s at s= %s theta= %s zeta= %s\n", ffmt_I(a, 8, gvec_n_warnings_occured),
          ffmt_E(b, 11, 3, m->detJ[imin]), ffmt_E(c, 11, 3, m->s_GP[imin / mn]), ffmt_E(d, 11, 3, x[2 * (imin % mn)]),
          ffmt_E(e, 11, 3, x[2 * (imin % mn) + 1]));
  fprintf(gvec_out, "                         ...max(J)= %s at s= %s theta= %s zeta= %s\n", ffmt_E(b, 11, 3, m->detJ[imax]),
          ffmt_E(c, 11, 3, m->s_GP[imax / mn]), ffmt_E(d, 11, 3, x[2 * (imax % mn)]),
          ffmt_E(e, 11, 3, x[2 * (imax % mn) + 1]));
}

static void dump_aux(const gvec_mhd3d *m) {
#define DA(nm) gvec_dump_r2("aux_" #nm, m->nm, m->mn_IP, m->nGP)
  DA(X1_IP_GP); DA(X2_IP_GP); DA(dX1_ds); DA(dX2_ds); DA(dX1_dthet); DA(dX2_dthet); DA(dX1_dzeta); DA(dX2_dzeta);
  DA(dLA_dthet); DA(dLA_dzeta); DA(J_h); DA(g_tt); DA(g_tz); DA(g_zz); DA(Jh_dq1); DA(Jh_dq2); DA(gtt_dq1);
  DA(gtt_dq2); DA(gtz_dq1); DA(gtz_dq2); DA(gzz_dq1); DA(gzz_dq2); DA(g_t1); DA(g_t2); DA(g_z1); DA(g_z2);
  DA(Gh11); DA(Gh22); DA(J_p); DA(detJ); DA(b_thet); DA(b_zeta); DA(sJ_bcov_thet); DA(sJ_bcov_zeta); DA(bbcov_sJ);
#undef DA
}

/* ------------------------------------------------------------------------------------------------ GPU, step 2 */
#ifdef GVEC_CUDA
/* the whole grid evaluation on the device: map 21 and all three bases on the GPU path */
static int gpu_grid_ok(const gvec_mhd3d *m) {
  return gvec_gpu_enabled() && m->hmap.which_hmap == 21 && gvec_fbase_gpu_ok(&m->X1_base.f) &&
         gvec_fbase_gpu_ok(&m->X2_base.f) && gvec_fbase_gpu_ok(&m->LA_base.f);
}
static void gpu_grid_desc(gvec_mhd3d *m, gvec_gpu_grid *G) {
  int nz = m->X1_base.f.mn_nyq[1];
  if (!m->gpu_frame) { /* frame per zeta, packed: T, Np, Bp, N, B, NxB, NN, NB, BB, NpN, NpB, BpN, BpB */
    m->gpu_frame = gvec_malloc(sizeof(double) * 25 * (size_t)nz);
    for (int j = 0; j < nz; j++) {
      const gvec_hmap_aux *a = &m->hmap_auxvar[j];
      double *f = m->gpu_frame + 25 * (size_t)j;
      for (int c = 0; c < 3; c++) {
        f[c] = a->T[c]; f[3 + c] = a->Np[c]; f[6 + c] = a->Bp[c];
        f[9 + c] = a->N[c]; f[12 + c] = a->B[c]; f[15 + c] = a->NxB[c];
      }
      f[18] = a->NN; f[19] = a->NB; f[20] = a->BB; f[21] = a->NpN; f[22] = a->NpB; f[23] = a->BpN; f[24] = a->BpB;
    }
  }
  G->key = m;
  G->nGP = m->nGP; G->mn_IP = m->mn_IP;
  G->nyq1 = m->X1_base.f.mn_nyq[0]; G->nyq2 = nz;
  G->frame = m->gpu_frame;
  G->w_GP = m->w_GP; G->pres_GP = m->pres_GP; G->chiPrime_GP = m->chiPrime_GP;
  G->phiPrime_GP = m->phiPrime_GP; G->phiPrime2_GP = m->phiPrime2_GP;
  G->mu_0 = m->mu_0; G->dthet_dzeta = m->dthet_dzeta;
}
/* copy the device grid arrays to the host arrays (for host code that reads them: totals, warnings, dumps) */
static void gpu_sync_host(gvec_mhd3d *m) {
  if (!m->gpu_host_stale) return;
  double *h[GA_N] = {m->X1_IP_GP, m->X2_IP_GP, m->dX1_ds, m->dX2_ds, m->dX1_dthet, m->dX2_dthet, m->dX1_dzeta,
                     m->dX2_dzeta, m->dLA_dthet, m->dLA_dzeta, m->J_h, m->g_tt, m->g_tz, m->g_zz, m->Jh_dq1, m->gtt_dq1,
                     m->gtz_dq1, m->gzz_dq1, m->Jh_dq2, m->gtt_dq2, m->gtz_dq2, m->gzz_dq2, m->g_t1, m->g_t2, m->g_z1,
                     m->g_z2, m->Gh11, m->Gh22, m->J_p, m->detJ, m->b_thet, m->b_zeta, m->sJ_p, m->sJ_h, m->sdetJ,
                     m->sJ_bcov_thet, m->sJ_bcov_zeta, m->bbcov_sJ};
  gvec_gpu_grid G;
  gpu_grid_desc(m, &G);
  gvec_gpu_grid_to_host(&G, h);
  m->gpu_host_stale = 0;
}
/* the three basis descriptors; idx arrays freed by gpu_descs_free */
static void gpu_descs(const gvec_mhd3d *m, gvec_gpu_fb d[3], int *idx[3]) {
  const gvec_fbase *f[3] = {&m->X1_base.f, &m->X2_base.f, &m->LA_base.f};
  for (int v = 0; v < 3; v++) {
    idx[v] = gvec_malloc(sizeof(int) * (size_t)(f[v]->modes > 0 ? f[v]->modes : 1));
    gvec_fbase_gpu_desc(f[v], &d[v], idx[v]);
  }
}
static void gpu_descs_free(int *idx[3]) { for (int v = 0; v < 3; v++) free(idx[v]); }
#endif

static void jac_decide(gvec_mhd3d *m, double min_detJ, double max_detJ, int *JacCheck);

#ifdef GVEC_CUDA
static void eval_aux_gpu(gvec_mhd3d *m, const gvec_solvar *U, int *JacCheck) {
  int nGP = m->nGP, m1 = m->X1_base.f.modes, m2 = m->X2_base.f.modes, mL = m->LA_base.f.modes;
  gvec_gpu_grid G;
  gpu_grid_desc(m, &G);
  gvec_gpu_fb d[3];
  int *idx[3];
  gpu_descs(m, d, idx);
  double *y = gvec_malloc(sizeof(double) * (size_t)nGP * (2 * (size_t)m1 + 2 * (size_t)m2 + mL));
  double *y1 = y, *y1s = y1 + (size_t)nGP * m1, *y2 = y1s + (size_t)nGP * m1, *y2s = y2 + (size_t)nGP * m2;
  double *yL = y2s + (size_t)nGP * m2;
  gvec_base_eval_s(&m->X1_base, 0, U->X1, y1);
  gvec_base_eval_s(&m->X1_base, DERIV_S, U->X1, y1s);
  gvec_base_eval_s(&m->X2_base, 0, U->X2, y2);
  gvec_base_eval_s(&m->X2_base, DERIV_S, U->X2, y2s);
  double mm[2];
  gvec_gpu_aux_A(&G, &d[0], &d[1], y1, y1s, y2, y2s, mm);
  m->gpu_aux_dev = 1;
  m->gpu_host_stale = 1;
  jac_decide(m, mm[0], mm[1], JacCheck);
  if (*JacCheck > -1) {
    gvec_base_eval_s(&m->LA_base, 0, U->LA, yL);
    gvec_gpu_aux_B(&G, &d[2], yL);
    if (gvec_dump_on()) { gpu_sync_host(m); dump_aux(m); }
  }
  free(y);
  gpu_descs_free(idx);
}
#endif

/* EvalAux Jacobian check from the range of detJ: sets *JacCheck (1 good, <= -1 bad when called with 2) or aborts
 * (called with 1) */
static void jac_decide(gvec_mhd3d *m, double min_detJ, double max_detJ, int *JacCheck) {
  double max_abs = fmax(fabs(min_detJ), fabs(max_detJ));
  int JacError = 0;
  if (min_detJ < 1.0e-12 * max_abs) {
    if (max_detJ < -1.0e-12 * max_abs) JacError = -3;
    else if (fmin(fabs(min_detJ), fabs(max_detJ)) <= 1.0e-12 * max_abs) JacError = -2;
    else JacError = -1;
  }
  if (JacError != 0) {
    if (*JacCheck == 1) {
#ifdef GVEC_CUDA
      gpu_sync_host(m); /* jac_warning reads detJ on the host */
#endif
      jac_warning(m);
      long r = 0;
      if (JacError == -3)
        gvec_abort_at(__FILE__, __LINE__, NULL, &r, NULL, "EvalAux: negative Jacobian found everywhere (max(detJ) < -1e-12*max|detJ|). Left-handed coordinates cannot be used!!!");
      if (JacError == -2)
        gvec_abort_at(__FILE__, __LINE__, NULL, &r, NULL, "EvalAux: relative Jacobian too small (|min(detJ)| <= 1e-12*max|detJ| or |max(detJ)|<= 1e-12*max|detJ|). !!!");
      gvec_abort_at(__FILE__, __LINE__, NULL, &r, NULL, "EvalAux: negative Jacobian found with sign change (min(detJ) < -1e-12*max|detJ| and max(detJ) > 1e-12*max|detJ| )!!!");
    } else if (*JacCheck == 2) {
      *JacCheck = JacError;
    }
  } else {
    *JacCheck = 1;
  }
}

void gvec_mhd3d_eval_aux(gvec_mhd3d *m, const gvec_solvar *U, int *JacCheck) {
  if (*JacCheck <= -1) {
    long ii = *JacCheck;
    gvec_abort_at(__FILE__, __LINE__, NULL, &ii, NULL, "You already called EvalAux, with a bad Jacobian, detJ < 1e-12*max|detJ|!!!");
  }
#ifdef GVEC_CUDA
  if (gpu_grid_ok(m)) {
    eval_aux_gpu(m, U, JacCheck);
    return;
  }
#endif
  m->gpu_aux_dev = 0;
  m->gpu_host_stale = 0;
  int ds[2] = {DERIV_S, 0};
  gvec_base_evalDOF_all(&m->X1_base, U->X1, m->X1_IP_GP, m->dX1_dthet, m->dX1_dzeta);
  gvec_base_evalDOF(&m->X1_base, ds, U->X1, m->dX1_ds);
  gvec_base_evalDOF_all(&m->X2_base, U->X2, m->X2_IP_GP, m->dX2_dthet, m->dX2_dzeta);
  gvec_base_evalDOF(&m->X2_base, ds, U->X2, m->dX2_ds);
  int nd[3] = {m->X1_base.f.mn_nyq[0], m->X1_base.f.mn_nyq[1], m->nGP};
  gvec_hmap_eval_all(&m->hmap, nd, 2, m->hmap_auxvar, m->X1_IP_GP, m->X2_IP_GP, m->dX1_dthet, m->dX2_dthet, m->dX1_dzeta,
                     m->dX2_dzeta, m->J_h, m->g_tt, m->g_tz, m->g_zz, m->Jh_dq1, m->gtt_dq1, m->gtz_dq1, m->gzz_dq1,
                     m->Jh_dq2, m->gtt_dq2, m->gtz_dq2, m->gzz_dq2, m->g_t1, m->g_t2, m->g_z1, m->g_z2, m->Gh11, m->Gh22);
  double min_detJ = HUGE_VAL, max_detJ = -HUGE_VAL;
  for (int g = 0; g < m->nGP; g++)
    for (int i = 0; i < m->mn_IP; i++) {
      size_t k = IG(i, g);
      m->J_p[k] = (m->dX1_ds[k] * m->dX2_dthet[k] - m->dX2_ds[k] * m->dX1_dthet[k]);
      m->detJ[k] = m->J_p[k] * m->J_h[k];
      min_detJ = fmin(min_detJ, m->detJ[k]);
      max_detJ = fmax(max_detJ, m->detJ[k]);
    }
  jac_decide(m, min_detJ, max_detJ, JacCheck);
  if (*JacCheck <= -1) return;
  gvec_base_evalDOF_all(&m->LA_base, U->LA, NULL, m->dLA_dthet, m->dLA_dzeta);
  for (int g = 0; g < m->nGP; g++)
    for (int i = 0; i < m->mn_IP; i++) {
      size_t k = IG(i, g);
      m->b_thet[k] = (m->chiPrime_GP[g] - m->phiPrime_GP[g] * m->dLA_dzeta[k]);
      m->b_zeta[k] = m->phiPrime_GP[g] * (1.0 + m->dLA_dthet[k]);
      m->sJ_p[k] = 1.0 / m->J_p[k];
      m->sJ_h[k] = 1.0 / m->J_h[k];
      m->sdetJ[k] = m->sJ_p[k] * m->sJ_h[k];
      m->sJ_bcov_thet[k] = (m->g_tt[k] * m->b_thet[k] + m->g_tz[k] * m->b_zeta[k]) * m->sdetJ[k];
      m->sJ_bcov_zeta[k] = (m->g_tz[k] * m->b_thet[k] + m->g_zz[k] * m->b_zeta[k]) * m->sdetJ[k];
      m->bbcov_sJ[k] = m->b_thet[k] * m->sJ_bcov_thet[k] + m->b_zeta[k] * m->sJ_bcov_zeta[k];
    }
  if (gvec_dump_on()) dump_aux(m);
}

void gvec_mhd3d_eval_totals(gvec_mhd3d *m, const gvec_solvar *U, double *vol, double *surfAvg) {
  int JacCheck = 2;
  gvec_mhd3d_eval_aux(m, U, &JacCheck);
  if (JacCheck <= -1) {
    long ii = JacCheck;
    gvec_abort_at(__FILE__, __LINE__, NULL, &ii, NULL, " bad Jacobian in EvalAux, called from EvalTotals!!!");
  }
#ifdef GVEC_CUDA
  gpu_sync_host(m); /* the sums below read J_h and J_p on the host */
#endif
  double v = 0.0, s = 0.0;
  for (int g = 0; g < m->nGP; g++)
    for (int i = 0; i < m->mn_IP; i++) {
      size_t k = IG(i, g);
      v = v + fabs(m->J_h[k] * m->J_p[k]) * m->w_GP[g];
      s = s + fabs(m->J_p[k]) * m->w_GP[g];
    }
  *vol = m->dthet_dzeta * v;
  *surfAvg = m->dthet_dzeta * s / (2.0 * 3.14159265358979323846264338327950288);
}

double gvec_mhd3d_eval_energy(gvec_mhd3d *m, const gvec_solvar *U, int callEvalAux, int *JacCheck) {
  if (callEvalAux) {
    gvec_mhd3d_eval_aux(m, U, JacCheck);
    if (*JacCheck <= -1) {
      fprintf(gvec_out, "... detJ<0 in EvalAux \n");
      return 1.0e30;
    }
  } else if (*JacCheck <= -1) {
    long ii = *JacCheck;
    gvec_abort_at(__FILE__, __LINE__, NULL, &ii, NULL, "You seem to have called EvalAux before, with a Jacobian  detJ< 1.0e-12*max|detJ|!!!");
  }
  double Wmag = 0.0, Wpres = 0.0;
#ifdef GVEC_CUDA
  if (m->gpu_aux_dev) { /* sums over the points of each Gauss point on the device, the rest as below */
    gvec_gpu_grid G;
    gpu_grid_desc(m, &G);
    double *s = gvec_malloc(sizeof(double) * 2 * (size_t)m->nGP);
    gvec_gpu_energy(&G, s, s + m->nGP);
    for (int g = 0; g < m->nGP; g++) {
      Wmag = Wmag + s[g] * m->w_GP[g];
      Wpres = Wpres + s[m->nGP + g] * m->pres_GP[g] * m->w_GP[g];
    }
    free(s);
  } else
#endif
  for (int g = 0; g < m->nGP; g++) {
    double Wmag_GP = 0.0, Vprime_GP = 0.0;
    const double *bb = m->bbcov_sJ + IG(0, g), *dj = m->detJ + IG(0, g);
    for (int i = 0; i < m->mn_IP; i++) Wmag_GP = Wmag_GP + bb[i];
    for (int i = 0; i < m->mn_IP; i++) Vprime_GP = Vprime_GP + dj[i];
    Wmag = Wmag + Wmag_GP * m->w_GP[g];
    Wpres = Wpres + Vprime_GP * m->pres_GP[g] * m->w_GP[g];
  }
  double W = m->dthet_dzeta * (0.5 * Wmag + m->mu_0 * m->sgammM1 * Wpres);
  gvec_dump_r0("energy_W", W);
  return W;
}

/* y(0:deg) = MATMUL(v(0:degGP), B(0:degGP,0:deg)), gfortran's inline expansion (objdump of EvalForce): per output an
 * in-order sum over the inner index k = 0..degGP starting from 0, the products of blocks of 4 and 2 rounded, and the
 * last product FUSED when the inner size degGP+1 is odd (scalar tail, vfmadd231sd): gvec_fdot. Sizes above the
 * inline limit would go to the library matmul (different summation order); not reached for degGP <= 16. */
static inline void vecmat(int nk, int nj, const double *v, int incv, const double *B, double *y) {
  for (int j = 0; j < nj; j++) y[j] = gvec_fdot_acc(0.0, nk, v, incv, B + (size_t)nk * j, 1);
}

/* F(:,iMode) radial projection: sum over elements of MATMUL(F_GP, base_GP) [+ MATMUL(Fds_GP, base_ds_GP)] */
static void radial_project(const gvec_mhd3d *m, const gvec_base *b, const double *F_GP, const double *Fds_GP, double *F) {
  const gvec_sbase *s = &b->s;
  int nB = s->nBase, deg = s->deg, dGP = m->degGP, nGP = m->nGP, modes = b->f.modes;
  double y1[64], y2[64];
  for (int im = 0; im < modes; im++) {
    double *Fm = F + (size_t)nB * im;
    for (int i = 0; i < nB; i++) Fm[i] = 0.0;
    for (int e = 1; e <= m->nElems; e++) {
      int g0 = (e - 1) * (dGP + 1), ib = s->base_offset[e - 1] - 1;
      vecmat(dGP + 1, deg + 1, F_GP + g0 + (size_t)nGP * im, 1, &SB_GP(s, s->base_GP, 0, 0, e), y1);
      if (Fds_GP) {
        vecmat(dGP + 1, deg + 1, Fds_GP + g0 + (size_t)nGP * im, 1, &SB_GP(s, s->base_ds_GP, 0, 0, e), y2);
        for (int j = 0; j <= deg; j++) Fm[ib + j] = Fm[ib + j] + y1[j] + y2[j];
      } else {
        for (int j = 0; j <= deg; j++) Fm[ib + j] = Fm[ib + j] + y1[j];
      }
    }
  }
}

/* projectIPtoDOF into row iGP of F_GP_IP(nGP, modes) */
static void project_row(const gvec_mhd3d *m, const gvec_fbase *f, int add, double factor, int deriv, const double *y_IP,
                        double *F_GP_IP, int g, double *row) {
  int modes = f->modes;
  if (add)
    for (int im = 0; im < modes; im++) row[im] = F_GP_IP[g + (size_t)m->nGP * im];
  gvec_fbase_projectIPtoDOF(f, add, factor, deriv, y_IP, row);
  for (int im = 0; im < modes; im++) F_GP_IP[g + (size_t)m->nGP * im] = row[im];
}

/* GPU path of the X1/X2 projections (gvec_gpu.h): F_GP = cY + d/dthet cYt + d/dzeta cYz (in this order, as the
 * project_row chain), Fds_GP = cYs; weight w_GP*dthet_dzeta per Gauss point */
static void project_gpu_X(const gvec_mhd3d *m, const gvec_fbase *f, const double *cY, const double *cYt, const double *cYz,
                          const double *cYs, double *FGP, double *FdsGP) {
  int nGP = m->nGP;
  double *fac = gvec_malloc(sizeof(double) * 3 * (size_t)nGP);
  for (int g = 0; g < nGP; g++) {
    double wg = m->w_GP[g] * m->dthet_dzeta;
    fac[g] = wg; fac[nGP + g] = wg; fac[2 * nGP + g] = wg;
  }
  const double *ins3[3] = {cY, cYt, cYz};
  int dv3[3] = {0, DERIV_THET, DERIV_ZETA};
  gvec_fbase_project_GP_gpu(f, nGP, 3, dv3, ins3, fac, FGP);
  const double *ins1[1] = {cYs};
  int dv1[1] = {0};
  gvec_fbase_project_GP_gpu(f, nGP, 1, dv1, ins1, fac, FdsGP);
  free(fac);
}

static void finalize_var(gvec_mhd3d *m, const gvec_base *b, const int *BC_type, gvec_banded *precond, double *F, int isLA,
                         const char *dumpname) {
  int nB = b->s.nBase, modes = b->f.modes;
  for (int im = 0; im < modes; im++) gvec_sbase_applyBCtoRHS(&b->s, F + (size_t)nB * im, BC_type + 2 * im);
  if (gvec_dump_on()) gvec_dump_r2(dumpname, F, nB, modes);
  if (m->PrecondType > 0) {
    for (int im = 0; im < modes; im++) gvec_banded_solve(&precond[im], 1, F + (size_t)nB * im);
  } else {
    if (isLA)
      for (int im = 0; im < modes; im++) gvec_banded_solve(&b->s.mass, 1, F + (size_t)nB * im);
    double z[2] = {0.0, 0.0};
    for (int im = 0; im < modes; im++) gvec_sbase_applyBCtoDOF(&b->s, F + (size_t)nB * im, BC_type + 2 * im, z);
  }
}

#ifdef GVEC_CUDA
/* eval_force with the grid arrays on the device: coefficients and Fourier projections on the GPU, then the radial
 * projection, boundary conditions and preconditioner solve on the CPU as in the CPU path */
static void eval_force_gpu(gvec_mhd3d *m, gvec_solvar *F) {
  int nGP = m->nGP, m1 = m->X1_base.f.modes, m2 = m->X2_base.f.modes, mL = m->LA_base.f.modes;
  gvec_gpu_grid G;
  gpu_grid_desc(m, &G);
  gvec_gpu_fb d[3];
  int *idx[3];
  gpu_descs(m, d, idx);
  double *w = gvec_malloc(sizeof(double) * (size_t)nGP * (2 * (size_t)m1 + 2 * (size_t)m2 + mL));
  double *F1 = w, *F1s = F1 + (size_t)nGP * m1, *F2 = F1s + (size_t)nGP * m1, *F2s = F2 + (size_t)nGP * m2;
  double *FL = F2s + (size_t)nGP * m2;
  gvec_gpu_force(&G, &d[0], &d[1], &d[2], F1, F1s, F2, F2s, FL);
  radial_project(m, &m->X1_base, F1, F1s, F->X1);
  radial_project(m, &m->X2_base, F2, F2s, F->X2);
  radial_project(m, &m->LA_base, FL, NULL, F->LA);
  free(w);
  gpu_descs_free(idx);
  finalize_var(m, &m->X1_base, m->X1_BC_type, m->precond_X1, F->X1, 0, "force_raw_X1");
  finalize_var(m, &m->X2_base, m->X2_BC_type, m->precond_X2, F->X2, 0, "force_raw_X2");
  finalize_var(m, &m->LA_base, m->LA_BC_type, m->precond_LA, F->LA, 1, "force_raw_LA");
  if (gvec_dump_on()) {
    gvec_dump_r2("force_X1", F->X1, m->X1_base.s.nBase, m->X1_base.f.modes);
    gvec_dump_r2("force_X2", F->X2, m->X2_base.s.nBase, m->X2_base.f.modes);
    gvec_dump_r2("force_LA", F->LA, m->LA_base.s.nBase, m->LA_base.f.modes);
  }
}
#endif

void gvec_mhd3d_eval_force(gvec_mhd3d *m, const gvec_solvar *U, int callEvalAux, int *JacCheck, gvec_solvar *F) {
  if (callEvalAux) gvec_mhd3d_eval_aux(m, U, JacCheck);
  if (*JacCheck <= -1) {
    long ii = *JacCheck;
    gvec_abort_at(__FILE__, __LINE__, NULL, &ii, NULL, "bad Jacobian was found when you call EvalAux before!!!");
  }
  if (m->PrecondType > 0) gvec_mhd3d_build_precond(m);
#ifdef GVEC_CUDA
  if (m->gpu_aux_dev) {
    eval_force_gpu(m, F);
    return;
  }
#endif
  int mn = m->mn_IP, nGP = m->nGP;
  size_t n = (size_t)mn * nGP;
  double *w = gvec_malloc(sizeof(double) * n * 8);
  double *dW = w, *btt = w + n, *btz = w + 2 * n, *bzz = w + 3 * n, *cY = w + 4 * n, *cYt = w + 5 * n, *cYz = w + 6 * n,
         *cYs = w + 7 * n;
  for (int g = 0; g < nGP; g++) {
    double p_mu_0 = m->mu_0 * m->pres_GP[g];
    for (int i = 0; i < mn; i++) {
      size_t k = IG(i, g);
      dW[k] = 0.5 * m->bbcov_sJ[k] * m->sdetJ[k] + p_mu_0;
      btt[k] = 0.5 * m->b_thet[k] * m->b_thet[k] * m->sdetJ[k];
      btz[k] = 0.5 * m->b_thet[k] * m->b_zeta[k] * m->sdetJ[k];
      bzz[k] = 0.5 * m->b_zeta[k] * m->b_zeta[k] * m->sdetJ[k];
    }
  }
  if (gvec_dump_on()) { /* same names as the instrumented Fortran (tools/patch_dbg.py) */
    gvec_dump_r2("f_dW", dW, mn, nGP); gvec_dump_r2("f_btt", btt, mn, nGP);
    gvec_dump_r2("f_btz", btz, mn, nGP); gvec_dump_r2("f_bzz", bzz, mn, nGP);
  }
  int mmax = m->X1_base.f.modes;
  if (m->X2_base.f.modes > mmax) mmax = m->X2_base.f.modes;
  if (m->LA_base.f.modes > mmax) mmax = m->LA_base.f.modes;
  double *FGP = gvec_malloc(sizeof(double) * (size_t)nGP * mmax), *FdsGP = gvec_malloc(sizeof(double) * (size_t)nGP * mmax);
  double *row = gvec_malloc(sizeof(double) * (size_t)mmax);
  /* ---- X1 */
  for (int g = 0; g < nGP; g++)
    for (int i = 0; i < mn; i++) {
      size_t k = IG(i, g);
      cY[k] = (dW[k] * m->J_p[k] * m->Jh_dq1[k] - btt[k] * m->gtt_dq1[k] - bzz[k] * m->gzz_dq1[k] -
               btz[k] * 2.0 * m->gtz_dq1[k]);
      cYt[k] = (-(dW[k] * m->J_h[k] * m->dX2_ds[k]) + 2.0 * (-(btt[k] * m->g_t1[k]) - btz[k] * m->g_z1[k]));
      cYz[k] = (2.0 * (-(bzz[k] * m->g_z1[k]) - btz[k] * m->g_t1[k]));
      cYs[k] = (dW[k] * m->J_h[k] * m->dX2_dthet[k]);
    }
  if (gvec_dump_on()) {
    gvec_dump_r2("f_cY1", cY, mn, nGP); gvec_dump_r2("f_cYt1", cYt, mn, nGP);
    gvec_dump_r2("f_cYz1", cYz, mn, nGP); gvec_dump_r2("f_cYs1", cYs, mn, nGP);
  }
  {
    const gvec_fbase *f = &m->X1_base.f;
    if (gvec_fbase_gpu_ok(f)) {
      project_gpu_X(m, f, cY, cYt, cYz, cYs, FGP, FdsGP);
    } else {
      for (int g = 0; g < nGP; g++) {
        double wg = m->w_GP[g] * m->dthet_dzeta;
        project_row(m, f, 0, wg, 0, cY + IG(0, g), FGP, g, row);
        project_row(m, f, 1, wg, DERIV_THET, cYt + IG(0, g), FGP, g, row);
        project_row(m, f, 1, wg, DERIV_ZETA, cYz + IG(0, g), FGP, g, row);
        project_row(m, f, 0, wg, 0, cYs + IG(0, g), FdsGP, g, row);
      }
    }
    if (gvec_dump_on()) {
      gvec_dump_r2("f_FGP1", FGP, nGP, m->X1_base.f.modes); gvec_dump_r2("f_FdsGP1", FdsGP, nGP, m->X1_base.f.modes);
    }
    radial_project(m, &m->X1_base, FGP, FdsGP, F->X1);
  }
  /* ---- X2 */
  for (int g = 0; g < nGP; g++)
    for (int i = 0; i < mn; i++) {
      size_t k = IG(i, g);
      cY[k] = (dW[k] * m->J_p[k] * m->Jh_dq2[k] - btt[k] * m->gtt_dq2[k] - bzz[k] * m->gzz_dq2[k] -
               btz[k] * 2.0 * m->gtz_dq2[k]);
      cYt[k] = (dW[k] * m->J_h[k] * m->dX1_ds[k] + 2.0 * (-(btt[k] * m->g_t2[k]) - btz[k] * m->g_z2[k]));
      cYz[k] = (2.0 * (-(bzz[k] * m->g_z2[k]) - btz[k] * m->g_t2[k]));
      cYs[k] = (-(dW[k] * m->J_h[k] * m->dX1_dthet[k]));
    }
  {
    const gvec_fbase *f = &m->X2_base.f;
    if (gvec_fbase_gpu_ok(f)) {
      project_gpu_X(m, f, cY, cYt, cYz, cYs, FGP, FdsGP);
    } else {
      for (int g = 0; g < nGP; g++) {
        double wg = m->w_GP[g] * m->dthet_dzeta;
        project_row(m, f, 0, wg, 0, cY + IG(0, g), FGP, g, row);
        project_row(m, f, 1, wg, DERIV_THET, cYt + IG(0, g), FGP, g, row);
        project_row(m, f, 1, wg, DERIV_ZETA, cYz + IG(0, g), FGP, g, row);
        project_row(m, f, 0, wg, 0, cYs + IG(0, g), FdsGP, g, row);
      }
    }
    radial_project(m, &m->X2_base, FGP, FdsGP, F->X2);
  }
  /* ---- LA */
  {
    const gvec_fbase *f = &m->LA_base.f;
    if (gvec_fbase_gpu_ok(f)) {
      double *fac = gvec_malloc(sizeof(double) * 2 * (size_t)nGP);
      for (int g = 0; g < nGP; g++) {
        double wg = m->phiPrime_GP[g] * m->w_GP[g] * m->dthet_dzeta;
        fac[g] = wg;
        fac[nGP + g] = -wg;
      }
      const double *ins[2] = {m->sJ_bcov_thet, m->sJ_bcov_zeta};
      int dv[2] = {DERIV_ZETA, DERIV_THET};
      gvec_fbase_project_GP_gpu(f, nGP, 2, dv, ins, fac, FGP);
      free(fac);
    } else {
      for (int g = 0; g < nGP; g++) {
        double wg = m->phiPrime_GP[g] * m->w_GP[g] * m->dthet_dzeta;
        project_row(m, f, 0, wg, DERIV_ZETA, m->sJ_bcov_thet + IG(0, g), FGP, g, row);
        project_row(m, f, 1, -wg, DERIV_THET, m->sJ_bcov_zeta + IG(0, g), FGP, g, row);
      }
    }
    radial_project(m, &m->LA_base, FGP, NULL, F->LA);
  }
  free(row); free(FGP); free(FdsGP); free(w);
  finalize_var(m, &m->X1_base, m->X1_BC_type, m->precond_X1, F->X1, 0, "force_raw_X1");
  finalize_var(m, &m->X2_base, m->X2_BC_type, m->precond_X2, F->X2, 0, "force_raw_X2");
  finalize_var(m, &m->LA_base, m->LA_BC_type, m->precond_LA, F->LA, 1, "force_raw_LA");
  if (gvec_dump_on()) {
    gvec_dump_r2("force_X1", F->X1, m->X1_base.s.nBase, m->X1_base.f.modes);
    gvec_dump_r2("force_X2", F->X2, m->X2_base.s.nBase, m->X2_base.f.modes);
    gvec_dump_r2("force_LA", F->LA, m->LA_base.s.nBase, m->LA_base.f.modes);
  }
}

/* ------------------------------------------------------------------------------------------------ preconditioner */

/* C(1:nr,1:nc) = MATMUL(A(1:nr,1:nk), B(1:nk,1:nc)), column-major with leading dims; fused accumulation over k */
static void matmul_small(int nr, int nk, int nc, const double *A, int lda, const double *B, int ldb, double *C, int ldc) {
  for (int j = 0; j < nc; j++)
    for (int i = 0; i < nr; i++) {
      double s = 0.0;
      for (int k = 0; k < nk; k++) s = fma(A[i + (size_t)lda * k], B[k + (size_t)ldb * j], s);
      C[i + (size_t)ldc * j] = s;
    }
}

/* boundary rows of the preconditioner (axis: rows 1:deg+1, edge: rows nBase-deg:nBase) */
static void precond_bc(const gvec_sbase *s, gvec_banded *P, const int BC[2]) {
  int deg = s->deg, nB = s->nBase, d1 = deg + 1;
  double Pm[64 * 128], Rm[64 * 64], T[64 * 128];
  memset(T, 0, sizeof(double) * (size_t)d1 * (2 * deg + 1)); /* filled by matmul_small; silences -Wmaybe-uninitialized */
  int tBC = BC[0], nD = SB_NDOF(s, tBC);
  if (nD > 0) {
    int nc = (2 * deg + 1 < nB) ? 2 * deg + 1 : nB; /* columns 1:nc */
    memset(Pm, 0, sizeof(double) * (size_t)d1 * (2 * deg + 1));
    for (int i = 1; i <= d1; i++)
      for (int j = 1; j <= ((deg + i < nB) ? deg + i : nB); j++) Pm[(i - 1) + d1 * (j - 1)] = gvec_banded_get(P, i, j);
    for (int i = 1; i <= d1; i++)
      for (int k = 1; k <= d1; k++) Rm[(i - 1) + d1 * (k - 1)] = SB_AX(s, s->R_Axis, i, k, tBC);
    matmul_small(d1, d1, nc, Rm, d1, Pm, d1, T, d1);
    memcpy(Pm, T, sizeof(double) * (size_t)d1 * nc);
    for (int i = 1; i <= nD; i++)
      for (int j = 1; j <= d1; j++) Pm[(i - 1) + d1 * (j - 1)] = SB_AX(s, s->A_Axis, i, j, tBC);
    for (int i = 1; i <= d1; i++)
      for (int j = 1; j <= ((deg + i < nB) ? deg + i : nB); j++) gvec_banded_set(P, i, j, Pm[(i - 1) + d1 * (j - 1)]);
  }
  tBC = BC[1];
  nD = SB_NDOF(s, tBC);
  if (nD > 0) {
    /* P_BCedge(nBase-deg:nBase, nBase-2*deg:nBase): row r = i-(nB-deg), column c = j-(nB-2*deg) */
    int c0 = nB - 2 * deg, ncol = 2 * deg + 1, jlo = (nB - 2 * deg > 1) ? nB - 2 * deg : 1;
    memset(Pm, 0, sizeof(double) * (size_t)d1 * ncol);
#define PE(i, j) Pm[((i) - (nB - deg)) + d1 * ((j) - c0)]
    for (int i = nB - deg; i <= nB; i++)
      for (int j = (i - deg > 1 ? i - deg : 1); j <= nB; j++) PE(i, j) = gvec_banded_get(P, i, j);
    for (int i = 0; i < d1; i++)
      for (int k = 0; k < d1; k++) Rm[i + d1 * k] = SB_ED(s, s->R_Edge, nB - deg + i, nB - deg + k, tBC);
    int nc = nB - jlo + 1;
    matmul_small(d1, d1, nc, Rm, d1, &PE(nB - deg, jlo), d1, T, d1);
    for (int j = 0; j < nc; j++)
      for (int i = 0; i < d1; i++) PE(nB - deg + i, jlo + j) = T[i + d1 * j];
    for (int i = nB - nD + 1; i <= nB; i++)
      for (int j = nB - deg; j <= nB; j++) PE(i, j) = SB_ED(s, s->A_Edge, i, j, tBC);
    for (int i = nB - deg; i <= nB; i++)
      for (int j = (i - deg > 1 ? i - deg : 1); j <= nB; j++) gvec_banded_set(P, i, j, PE(i, j));
#undef PE
  }
}

/* product rounded to double: the compiler may not fuse it into an add (see GVEC_NOFUSE in gvec_util.h) */
static inline double rmul(double a, double b) {
  double p = a * b;
  GVEC_NOFUSE(p);
  return p;
}

/* D_buf columns (0-based): 0 DX1_tt 1 DX1_tz 2 DX1_zz 3 DX1 4 DX1_ss 5 DX2_tt 6 DX2_tz 7 DX2_zz 8 DX2 9 DX2_ss
 * 10 DLA_tt 11 DLA_tz 12 DLA_zz */
void gvec_mhd3d_build_precond(gvec_mhd3d *m) {
  int mn = m->mn_IP, nGP = m->nGP;
  double *D = m->D_buf;
  memset(D, 0, sizeof(double) * (size_t)nGP * 13);
  double smn_IP = 1.0 / (double)mn;
#ifdef GVEC_CUDA
  int gpuD = m->gpu_aux_dev;
  if (gpuD) { /* the 13 x nGP grid sums on the device; the per-mode assembly below is unchanged */
    gvec_gpu_grid G;
    gpu_grid_desc(m, &G);
    gvec_gpu_precond_D(&G, D);
  }
#else
  int gpuD = 0;
#endif
  double *A = gvec_malloc(sizeof(double) * (size_t)mn), *B = gvec_malloc(sizeof(double) * (size_t)mn);
  double *E = gvec_malloc(sizeof(double) * (size_t)mn);
#define COL(c) D[g + (size_t)nGP * (c)]
  for (int g = 0; g < (gpuD ? 0 : nGP); g++) {
    double sw = smn_IP * m->w_GP[g];
    const double *bb = m->bbcov_sJ + IG(0, g), *sJp = m->sJ_p + IG(0, g), *sJh = m->sJ_h + IG(0, g);
    const double *sd = m->sdetJ + IG(0, g), *bt = m->b_thet + IG(0, g), *bz = m->b_zeta + IG(0, g);
    for (int v = 0; v < 2; v++) {
      const double *dXo_dthet = v == 0 ? m->dX2_dthet + IG(0, g) : m->dX1_dthet + IG(0, g);
      const double *dXo_ds = v == 0 ? m->dX2_ds + IG(0, g) : m->dX1_ds + IG(0, g);
      const double *Jdq = v == 0 ? m->Jh_dq1 + IG(0, g) : m->Jh_dq2 + IG(0, g);
      const double *gtt = v == 0 ? m->gtt_dq1 + IG(0, g) : m->gtt_dq2 + IG(0, g);
      const double *gtz = v == 0 ? m->gtz_dq1 + IG(0, g) : m->gtz_dq2 + IG(0, g);
      const double *gzz = v == 0 ? m->gzz_dq1 + IG(0, g) : m->gzz_dq2 + IG(0, g);
      const double *gt = v == 0 ? m->g_t1 + IG(0, g) : m->g_t2 + IG(0, g);
      const double *gz = v == 0 ? m->g_z1 + IG(0, g) : m->g_z2 + IG(0, g);
      const double *Gh = v == 0 ? m->Gh11 + IG(0, g) : m->Gh22 + IG(0, g);
      double sg = v == 0 ? 1.0 : -1.0; /* X2: -(2*(sJ_p*dX1_ds))*(...) */
      int o = 5 * v;
      /* D_ss = SUM(bbcov_sJ*(sJ_p*dXo_dthet)**2) */
      for (int i = 0; i < mn; i++) { double t = sJp[i] * dXo_dthet[i]; A[i] = bb[i]; B[i] = t * t; }
      COL(o + 4) = sw * gvec_fdot(mn, A, 1, B, 1);
      /* The loops below reproduce the floating-point operations of the gfortran -O3 -march=native loops of
       * BuildPrecond (objdump of mhd3d_evalfunc.F90.o, docs/HISTORY.md): every product that is rounded is rounded
       * (rmul), every fused one is an explicit fma, so the result does not depend on how gcc contracts this C code.
       * Each SUM is vectorised in blocks of 4 and 2 elements and ends in a scalar loop for the last element of an odd
       * count; the scalar version fuses differently in D_tt and D_tz of X1 (tail), the others use one pattern. */
      int odd = mn & 1;
      /* D = SUM((sJ_h*Jh_dq)*(bbcov_sJ*(sJ_h*Jh_dq) - sdetJ*(b_t*(b_t*gtt_dq + 2*b_z*gtz_dq) + b_z*b_z*gzz_dq))) */
      for (int i = 0; i < mn; i++) {
        double Y = rmul(sJh[i], Jdq[i]);
        double in1 = fma(bt[i], gtt[i], rmul(bz[i] + bz[i], gtz[i]));
        double Q = fma(in1, bt[i], rmul(rmul(bz[i], bz[i]), gzz[i]));
        A[i] = Y;
        B[i] = fma(Y, bb[i], -rmul(Q, sd[i]));
      }
      COL(o + 3) = sw * gvec_fdot(mn, A, 1, B, 1);
      /* D_tt = SUM(bbcov_sJ*(sJ_p*dXo_ds)**2 + b_t*sdetJ*((+-2*(sJ_p*dXo_ds))*(b_t*g_t + b_z*g_z) + b_t*Gh)) */
      for (int i = 0; i < mn; i++) {
        int tail = odd && i == mn - 1;
        double t = rmul(sJp[i], dXo_ds[i]), t2 = t + t;
        double inner = fma(bt[i], gt[i], rmul(bz[i], gz[i]));
        double Z;
        if (v == 1) Z = fma(bt[i], Gh[i], -rmul(t2, inner));
        else if (tail) Z = fma(bt[i], Gh[i], rmul(t2, inner));
        else Z = fma(t2, inner, rmul(bt[i], Gh[i]));
        E[i] = fma(rmul(t, t), bb[i], rmul(rmul(bt[i], sd[i]), Z));
      }
      { double s = 0.0; for (int i = 0; i < mn; i++) s = s + E[i]; COL(o + 0) = sw * s; }
      /* D_tz = SUM(b_z*sdetJ*((+-2*(sJ_p*dXo_ds))*(b_t*g_t + b_z*g_z) + b_t*2*Gh)) */
      for (int i = 0; i < mn; i++) {
        int tail = odd && i == mn - 1;
        double t = rmul(sJp[i], dXo_ds[i]), t2 = t + t, b2 = bt[i] + bt[i];
        double inner = fma(bt[i], gt[i], rmul(bz[i], gz[i]));
        A[i] = rmul(bz[i], sd[i]);
        if (v == 1) B[i] = fma(b2, Gh[i], -rmul(t2, inner));
        else if (tail) B[i] = fma(b2, Gh[i], rmul(t2, inner));
        else B[i] = fma(t2, inner, rmul(b2, Gh[i]));
      }
      COL(o + 1) = sw * gvec_fdot(mn, A, 1, B, 1);      /* D_zz = SUM(b_z*b_z*sdetJ*Gh) */
      for (int i = 0; i < mn; i++) A[i] = bz[i] * bz[i] * sd[i];
      COL(o + 2) = sw * gvec_fdot(mn, A, 1, Gh, 1);
      (void)sg;
    }
    const double *gzz = m->g_zz + IG(0, g), *gtz = m->g_tz + IG(0, g), *gtt = m->g_tt + IG(0, g);
    double pp = m->phiPrime2_GP[g];
    COL(10) = sw * pp * gvec_fdot(mn, gzz, 1, sd, 1);
    COL(11) = -2.0 * sw * pp * gvec_fdot(mn, gtz, 1, sd, 1);
    COL(12) = sw * pp * gvec_fdot(mn, gtt, 1, sd, 1);
  }
  free(A); free(B); free(E);
  if (gvec_dump_on()) gvec_dump_r2("precond_Dbuf", D, nGP, 13);
  /* assemble per mode */
  const gvec_base *bs[3] = {&m->X1_base, &m->X2_base, &m->LA_base};
  gvec_banded *pc[3] = {m->precond_X1, m->precond_X2, m->precond_LA};
  const int *bct[3] = {m->X1_BC_type, m->X2_BC_type, m->LA_BC_type};
  double *Dmn = gvec_malloc(sizeof(double) * (size_t)nGP), *Ai = gvec_malloc(sizeof(double) * 64);
  for (int v = 0; v < 3; v++) {
    const gvec_sbase *s = &bs[v]->s;
    const gvec_fbase *f = &bs[v]->f;
    int deg = s->deg, dGP = m->degGP, nB = s->nBase;
    const double *Dt = D + (size_t)nGP * (v < 2 ? 5 * v + 0 : 10), *Dz = D + (size_t)nGP * (v < 2 ? 5 * v + 1 : 11);
    const double *Dzz = D + (size_t)nGP * (v < 2 ? 5 * v + 2 : 12), *D0 = D + (size_t)nGP * (5 * v + 3);
    const double *Dss = D + (size_t)nGP * (5 * v + 4);
    if (v < 2) {
      double sabs = 0.0;
      for (int g = 0; g < nGP; g++) sabs = sabs + fabs(Dss[g]);
      if (sabs < (double)nGP * 1.0E-10)
        fprintf(gvec_out, " WARNING: very small DX%d_ss: m,n,SUM(|DX%d_ss|)= %s\n", v + 1, v + 1, gvec_fmt_list_real(sabs));
    }
    for (int im = 0; im < f->modes; im++) {
      gvec_banded *P = &pc[v][im];
      double norm_mn = 1.0 / f->snorm_base[im];
      int mm = f->Xmn[2 * im], nn = f->Xmn[2 * im + 1];
      double m2 = (double)(mm * mm), mnn = (double)(mm * nn), n2 = (double)(nn * nn);
      gvec_banded_reset(P);
      if (v < 2) {
        for (int g = 0; g < nGP; g++) Dmn[g] = (D0[g] + m2 * Dt[g] - mnn * Dz[g] + n2 * Dzz[g]);
        for (int e = 1; e <= m->nElems; e++) {
          int g0 = (e - 1) * (dGP + 1), ib = s->base_offset[e - 1];
          for (int i = 0; i <= deg; i++)
            for (int j = 0; j <= deg; j++) {
              const double *bdi = &SB_GP(s, s->base_ds_GP, 0, i, e), *bdj = &SB_GP(s, s->base_ds_GP, 0, j, e);
              const double *bi = &SB_GP(s, s->base_GP, 0, i, e), *bj = &SB_GP(s, s->base_GP, 0, j, e);
              double sum = 0.0;
              for (int k = 0; k <= dGP; k++)
                sum = sum + (bdi[k] * Dss[g0 + k] * bdj[k] + bi[k] * Dmn[g0 + k] * bj[k]);
              gvec_banded_add(P, ib + i, ib + j, (sum * norm_mn));
            }
        }
      } else if (f->zero_odd_even[im] != MN_ZERO) {
        for (int g = 0; g < nGP; g++) Dmn[g] = ((m2 * Dt[g] - mnn * Dz[g] + n2 * Dzz[g])) * norm_mn;
        double sabs = 0.0, ssum = 0.0;
        for (int g = 0; g < nGP; g++) { sabs = sabs + fabs(Dmn[g]); ssum = ssum + Dmn[g]; }
        if (sabs < (double)nGP * 1.0E-10)
          fprintf(gvec_out, " WARNING: small DLA: m,n,SUM(|DLA_mn|)= %s\n", gvec_fmt_list_iir(mm, nn, ssum));
        for (int e = 1; e <= m->nElems; e++) {
          int g0 = (e - 1) * (dGP + 1), ib = s->base_offset[e - 1];
          for (int i = 0; i <= deg; i++)
            for (int j = 0; j <= deg; j++) {
              const double *bi = &SB_GP(s, s->base_GP, 0, i, e), *bj = &SB_GP(s, s->base_GP, 0, j, e);
              for (int k = 0; k <= dGP; k++) Ai[k] = bi[k] * Dmn[g0 + k];
              gvec_banded_add(P, ib + i, ib + j, gvec_fdot(dGP + 1, Ai, 1, bj, 1));
            }
        }
      } else {
        for (int ib = 1; ib <= nB; ib++) gvec_banded_set(P, ib, ib, 1.0);
      }
      precond_bc(s, P, bct[v] + 2 * im);
    }
  }
  free(Dmn); free(Ai);
  if (gvec_dump_on()) {
    gvec_dump_r2("precond_X1_q_mode1", m->precond_X1[0].q, m->precond_X1[0].ldab, m->X1_base.s.nBase);
    gvec_dump_r2("precond_X2_q_mode1", m->precond_X2[0].q, m->precond_X2[0].ldab, m->X2_base.s.nBase);
    gvec_dump_r2("precond_LA_q_mode1", m->precond_LA[0].q, m->precond_LA[0].ldab, m->LA_base.s.nBase);
  }
  for (int v = 0; v < 3; v++)
    for (int im = 0; im < bs[v]->f.modes; im++) gvec_banded_factorize(&pc[v][im]);
#undef COL
}

void gvec_mhd3d_evalfunc_free(gvec_mhd3d *m) {
  double **a[] = {&m->s_GP, &m->w_GP, &m->zeta_IP, &m->pres_GP, &m->chiPrime_GP, &m->phiPrime_GP, &m->phiPrime2_GP,
                  &m->X1_IP_GP, &m->X2_IP_GP, &m->J_h, &m->J_p, &m->sJ_h, &m->sJ_p, &m->detJ, &m->sdetJ, &m->dX1_ds,
                  &m->dX2_ds, &m->dX1_dthet, &m->dX2_dthet, &m->dLA_dthet, &m->dX1_dzeta, &m->dX2_dzeta,
                  &m->dLA_dzeta, &m->b_thet, &m->b_zeta, &m->sJ_bcov_thet, &m->sJ_bcov_zeta, &m->bbcov_sJ, &m->g_tt,
                  &m->g_tz, &m->g_zz, &m->g_t1, &m->g_t2, &m->g_z1, &m->g_z2, &m->Jh_dq1, &m->Jh_dq2, &m->gtt_dq1,
                  &m->gtt_dq2, &m->gtz_dq1, &m->gtz_dq2, &m->gzz_dq1, &m->gzz_dq2, &m->Gh11, &m->Gh22, &m->D_buf,
                  &m->gpu_frame};
  for (size_t k = 0; k < sizeof a / sizeof a[0]; k++) { free(*a[k]); *a[k] = NULL; }
  gvec_gpu_grid_forget(m);
  m->gpu_aux_dev = m->gpu_host_stale = 0;
  gvec_base *bs[3] = {&m->X1_base, &m->X2_base, &m->LA_base};
  gvec_banded **pc[3] = {&m->precond_X1, &m->precond_X2, &m->precond_LA};
  for (int v = 0; v < 3; v++)
    if (*pc[v]) {
      for (int i = 0; i < bs[v]->f.modes; i++) gvec_banded_free(&(*pc[v])[i]);
      free(*pc[v]);
      *pc[v] = NULL;
    }
}
