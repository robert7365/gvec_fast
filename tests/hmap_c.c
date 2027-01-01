/* Mirror of hmap_f.f90. usage: hmap_c <parameterfile> <which_hmap> <fdir> <cdir> */
#include "cdump.h"
#include "hmap.h"
#include "readin.h"

#define NZ 24
#define NPT 16
static const char *F, *C;
static char pre[16];

static const char *nm(const char *s) {
  static char b[128];
  snprintf(b, sizeof b, "%s%s", pre, s);
  return b;
}
static double *rd(const char *s, long *n) {
  double *a = cdump_read(F, nm(s), n);
  return a;
}

static void pack_aux(const gvec_hmap *h, int n, const gvec_hmap_aux *x, double *a, int *nrow) {
  for (int j = 0; j < n; j++) {
    const gvec_hmap_aux *v = &x[j];
    double *o = a + (size_t)(h->which_hmap == 21 ? 44 : (h->which_hmap == 1 ? 2 : 20)) * j;
    int k = 0;
#define P3(f) do { o[k++] = (f)[0]; o[k++] = (f)[1]; o[k++] = (f)[2]; } while (0)
    o[k++] = v->zeta;
    if (h->which_hmap == 1) {
      o[k++] = v->do_2nd_der ? 1.0 : 0.0;
    } else if (h->which_hmap == 21) {
      P3(v->X0); P3(v->T); P3(v->N); P3(v->B); P3(v->Np); P3(v->Bp); P3(v->NxB); P3(v->NpxB); P3(v->NxBp);
      o[k++] = v->NN; o[k++] = v->BB; o[k++] = v->NB; o[k++] = v->NpN; o[k++] = v->NpB; o[k++] = v->BpN; o[k++] = v->BpB;
      P3(v->Tp); P3(v->Npp); P3(v->Bpp);
    } else {
      o[k++] = v->lp; o[k++] = v->kappa; o[k++] = v->tau; o[k++] = v->sigma;
      o[k++] = v->lp_p; o[k++] = v->kappa_p; o[k++] = v->tau_p;
      P3(v->X0); P3(v->T); P3(v->N); P3(v->B);
    }
#undef P3
    *nrow = k;
  }
}

int main(int argc, char **argv) {
  if (argc != 5) { fprintf(stderr, "usage: hmap_c ini which fdir cdir\n"); return 1; }
  int which = atoi(argv[2]);
  F = argv[3]; C = argv[4];
  snprintf(pre, sizeof pre, "h%d_", which);
  readin_fill(argv[1]);
  gvec_hmap h;
  gvec_hmap_new(&h, which);
  long n;
  double *zl = rd("in_zl", &n), *q = rd("in_q", &n), *qL = rd("in_qL", &n), *qR = rd("in_qR", &n), *qv = rd("in_qv", &n);
  int ints[3] = {h.nfp, h.n_max, h.which_hmap};
  cdump_i(C, nm("ints"), ints, 1, 3, 0, 0);
  static double tnb[3 * 9 * NZ];
  if (which == 21) {
    int s[2] = {h.sgn_rot, h.nzeta};
    cdump_i(C, nm("sgn_rot"), s, 1, 2, 0, 0);
    cdump_r(C, nm("xyz_hat"), h.xyz_hat, 2, 3, h.fb_hat.modes, 0, 0);
    cdump_r(C, nm("Nxyz_hat"), h.Nxyz_hat, 2, 3, h.fb_hat.modes, 0, 0);
    cdump_r(C, nm("Bxyz_hat"), h.Bxyz_hat, 2, 3, h.fb_hat.modes, 0, 0);
    for (int i = 0; i < NZ; i++) {
      double *t = tnb + 27 * i;
      gvec_hmap_axisNB_eval_TNB(&h, zl[i], t, t + 3, t + 6, t + 9, t + 12, t + 15, t + 18, t + 21, t + 24);
    }
    cdump_r(C, nm("TNB"), tnb, 3, 3, 9, NZ, 0);
    static double t1[3 * 6 * NZ];
    for (int i = 0; i < NZ; i++) {
      double *t = t1 + 18 * i;
      gvec_hmap_axisNB_eval_TNB(&h, zl[i], t, t + 3, t + 6, t + 9, t + 12, t + 15, NULL, NULL, NULL);
    }
    cdump_r(C, nm("TNB1"), t1, 3, 3, 6, NZ, 0);
  } else if (which == 20) {
    for (int i = 0; i < NZ; i++) {
      double *t = tnb + 15 * i;
      gvec_hmap_frenet_eval_X0(&h, zl[i], t, t + 3, t + 6, t + 9, t + 12);
    }
    cdump_r(C, nm("X0"), tnb, 3, 3, 5, NZ, 0);
    double sg[NZ];
    for (int i = 0; i < NZ; i++) sg[i] = gvec_hmap_frenet_sigma(&h, zl[i]);
    cdump_r(C, nm("sigma"), sg, 1, NZ, 0, 0, 0);
  }
  gvec_hmap_aux xv[NZ];
  static double auxp[44 * NZ];
  int nrow = 0;
  for (int d = 0; d <= 1; d++) {
    gvec_hmap_new_auxvar(&h, NZ, zl, d, xv);
    pack_aux(&h, NZ, xv, auxp, &nrow);
    cdump_r(C, nm(d ? "aux1" : "aux0"), auxp, 2, nrow, NZ, 0, 0);
  }
  int nd[3] = {5, 4, 3}, m = 5 * 4 * 3;
  double *inp = rd("in_all", &n);
  double *outp = calloc((size_t)m * 18, sizeof(double));
  for (int dz = 1; dz <= 3; dz++) {
    gvec_hmap_new_auxvar(&h, nd[dz - 1], zl, 0, xv);
    double *o[18];
    for (int k = 0; k < 18; k++) o[k] = outp + (size_t)m * k;
    gvec_hmap_eval_all(&h, nd, dz, xv, inp, inp + m, inp + 2 * m, inp + 3 * m, inp + 4 * m, inp + 5 * m, o[0], o[1],
                       o[2], o[3], o[4], o[5], o[6], o[7], o[8], o[9], o[10], o[11], o[12], o[13], o[14], o[15], o[16],
                       o[17]);
    char b[16];
    snprintf(b, sizeof b, "all%d", dz);
    long dims[4] = {5, 4, 3, 18};
    cdump_write(C, nm(b), 4, dims, 0, outp);
  }
  static double r3[3 * NPT], rdx[12 * NPT], rddx[18 * NPT], rs[NPT * 4];
  for (int i = 0; i < NPT; i++) {
    const double *qi = q + 3 * i;
    gvec_hmap_eval(&h, qi, r3 + 3 * i);
    gvec_hmap_eval_dxdq(&h, qi, qv + 3 * i, rdx + 12 * i);
    gvec_hmap_get_dx_dqi(&h, qi, rdx + 12 * i + 3, rdx + 12 * i + 6, rdx + 12 * i + 9);
    double *d = rddx + 18 * i;
    gvec_hmap_get_ddx_dqij(&h, qi, d, d + 3, d + 6, d + 9, d + 12, d + 15);
    rs[i] = gvec_hmap_eval_Jh(&h, qi);
    rs[i + NPT] = gvec_hmap_eval_Jh_dq(&h, qi, qv + 3 * i);
    rs[i + 2 * NPT] = gvec_hmap_eval_gij(&h, qL + 3 * i, qi, qR + 3 * i);
    rs[i + 3 * NPT] = gvec_hmap_eval_gij_dq(&h, qL + 3 * i, qi, qR + 3 * i, qv + 3 * i);
  }
  cdump_r(C, nm("pw_eval"), r3, 2, 3, NPT, 0, 0);
  cdump_r(C, nm("pw_dx"), rdx, 3, 3, 4, NPT, 0);
  cdump_r(C, nm("pw_ddx"), rddx, 3, 3, 6, NPT, 0);
  cdump_r(C, nm("pw_s"), rs, 2, NPT, 4, 0, 0);
  gvec_hmap_aux xv2[NPT];
  double z2[NPT];
  for (int i = 0; i < NPT; i++) z2[i] = q[3 * i + 2];
  gvec_hmap_new_auxvar(&h, NPT, z2, 1, xv2);
  for (int i = 0; i < NPT; i++) {
    double q1 = q[3 * i], q2 = q[3 * i + 1];
    const double *a = qL + 3 * i, *b = qR + 3 * i, *v = qv + 3 * i;
    gvec_hmap_eval_aux(&h, q1, q2, &xv2[i], r3 + 3 * i);
    gvec_hmap_eval_dxdq_aux(&h, q1, q2, v[0], v[1], v[2], &xv2[i], rdx + 12 * i);
    gvec_hmap_get_dx_dqi_aux(&h, q1, q2, &xv2[i], rdx + 12 * i + 3, rdx + 12 * i + 6, rdx + 12 * i + 9);
    double *d = rddx + 18 * i;
    gvec_hmap_get_ddx_dqij_aux(&h, q1, q2, &xv2[i], d, d + 3, d + 6, d + 9, d + 12, d + 15);
    rs[i] = gvec_hmap_eval_Jh_aux(&h, q1, q2, &xv2[i]);
    rs[i + NPT] = gvec_hmap_eval_Jh_dq_aux(&h, q1, q2, v[0], v[1], v[2], &xv2[i]);
    rs[i + 2 * NPT] = gvec_hmap_eval_gij_aux(&h, a[0], a[1], a[2], q1, q2, b[0], b[1], b[2], &xv2[i]);
    rs[i + 3 * NPT] = gvec_hmap_eval_gij_dq_aux(&h, a[0], a[1], a[2], q1, q2, b[0], b[1], b[2], v[0], v[1], v[2], &xv2[i]);
  }
  cdump_r(C, nm("pa_eval"), r3, 2, 3, NPT, 0, 0);
  cdump_r(C, nm("pa_dx"), rdx, 3, 3, 4, NPT, 0);
  cdump_r(C, nm("pa_ddx"), rddx, 3, 3, 6, NPT, 0);
  cdump_r(C, nm("pa_s"), rs, 2, NPT, 4, 0, 0);
  /* inputs written back so that every Fortran dump has a C counterpart */
  cdump_r(C, nm("in_zl"), zl, 1, NZ, 0, 0, 0);
  cdump_r(C, nm("in_q"), q, 2, 3, NPT, 0, 0);
  cdump_r(C, nm("in_qL"), qL, 2, 3, NPT, 0, 0);
  cdump_r(C, nm("in_qR"), qR, 2, 3, NPT, 0, 0);
  cdump_r(C, nm("in_qv"), qv, 2, 3, NPT, 0, 0);
  long di[4] = {5, 4, 3, 6};
  cdump_write(C, nm("in_all"), 4, di, 0, inp);
  gvec_hmap_free(&h);
  return 0;
}
