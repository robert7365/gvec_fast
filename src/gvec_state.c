/* Port of MODgvec_py_state (src/pygvec/state.F90, GVEC v1.5.1) without the Boozer transform, and of find_pest_angles,
 * get_pest_newton, pest_newton_FRdFR (src/transform_sfl/transform_sfl.F90) and NewtonRoot1D_FdF (src/globals/newton.F90).
 * Serial: the OpenMP loops of the Fortran are independent per point, so the order does not change results.
 * FMA patterns from the disassembly of state.F90.o and newton.F90.o (serial reference build):
 *   evaluate_hmap: e = fma(dX1, dx_dq1, dX2*dx_dq2) per component, e_zeta adds dx_dq3 afterwards;
 *   evaluate_metric_derivs: 2*g + g_dq = fma(2, g, g_dq); three-term sums left to right;
 *   NewtonRoot1D_FdF: restart guess fma(b-a, 0.01, xin); reduced step ((dx/|dx|)*0.1)*maxstep. */
#include "gvec_state.h"
#include "ffmt.h"
#include "gvec_util.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double PI_ = 3.14159265358979323846264338327950288; /* ACOS(-1.0_wp) */

/* CHARACTER(LEN=2) selection string: first two characters, trailing blanks removed */
static void sel2(char out[3], const char *s) {
  out[0] = out[1] = out[2] = '\0';
  if (s) {
    for (int i = 0; i < 2 && s[i]; i++) out[i] = s[i];
  }
  for (int i = 1; i >= 0 && (out[i] == ' ' || out[i] == '\0'); i--) out[i] = '\0';
}

static const gvec_base *select_base(const gvec_mhd3d *m, const char *var) {
  char v[3];
  sel2(v, var);
  if (strcmp(v, "X1") == 0) return &m->X1_base;
  if (strcmp(v, "X2") == 0) return &m->X2_base;
  if (strcmp(v, "LA") == 0) return &m->LA_base;
  GVEC_ABORT(NULL, "ERROR: variable \"%s\" not recognized", v);
}

static const gvec_base *select_base_dofs(const gvec_mhd3d *m, const gvec_solvar *U, const char *var, const double **dofs) {
  const gvec_base *b = select_base(m, var);
  *dofs = (b == &m->X1_base) ? U->X1 : (b == &m->X2_base) ? U->X2 : U->LA;
  return b;
}

static void select_derivs(const char *sel_s, const char *sel_f, int *ds, int *df) {
  char s[3], f[3];
  sel2(s, sel_s);
  sel2(f, sel_f);
  *ds = strcmp(s, "s") == 0 ? DERIV_S : strcmp(s, "ss") == 0 ? DERIV_S_S : 0;
  *df = strcmp(f, "t") == 0 ? DERIV_THET : strcmp(f, "tt") == 0 ? DERIV_THET_THET : strcmp(f, "z") == 0 ? DERIV_ZETA
      : strcmp(f, "zz") == 0 ? DERIV_ZETA_ZETA : strcmp(f, "tz") == 0 ? DERIV_THET_ZETA : 0;
}

/* ------------------------------------------------------------------------------------------------ properties */
int gvec_st_nfp(const gvec_mhd3d *m) { return m->X1_base.f.nfp; }

void gvec_st_get_integration_points_num(const gvec_mhd3d *m, const char *var, int *n_s, int *n_t, int *n_z) {
  const gvec_base *b = select_base(m, var);
  *n_s = b->s.nGP;
  *n_t = b->f.mn_nyq[0];
  *n_z = b->f.mn_nyq[1];
}

void gvec_st_get_integration_points(const gvec_mhd3d *m, const char *var, double *s_GP, double *s_w, double *t_w,
                                    double *z_w) {
  const gvec_base *b = select_base(m, var);
  memcpy(s_GP, b->s.s_GP, sizeof(double) * (size_t)b->s.nGP);
  memcpy(s_w, b->s.w_GP, sizeof(double) * (size_t)b->s.nGP);
  *t_w = b->f.d_thet;
  *z_w = b->f.d_zeta;
}

int gvec_st_get_sgrid_nelems(const gvec_mhd3d *m) { return m->sgrid.nElems; }

void gvec_st_get_sgrid_positions(const gvec_mhd3d *m, double *s_pos) {
  memcpy(s_pos, m->sgrid.sp, sizeof(double) * (size_t)(m->sgrid.nElems + 1));
}

int gvec_st_get_modes(const gvec_mhd3d *m, const char *var) { return select_base(m, var)->f.modes; }

void gvec_st_get_mn_max(const gvec_mhd3d *m, const char *var, int *m_max, int *n_max) {
  const gvec_base *b = select_base(m, var);
  *m_max = b->f.mn_max[0];
  *n_max = b->f.mn_max[1];
}

int gvec_st_get_mn_IP(const gvec_mhd3d *m, const char *var) { return select_base(m, var)->f.mn_IP; }
int gvec_st_get_s_nbase(const gvec_mhd3d *m, const char *var) { return select_base(m, var)->s.nBase; }

void gvec_st_get_s_IP(const gvec_mhd3d *m, const char *var, double *s_IP) {
  const gvec_base *b = select_base(m, var);
  memcpy(s_IP, b->s.s_IP, sizeof(double) * (size_t)b->s.nBase);
}

/* ------------------------------------------------------------------------------------------------ basis evaluation */
void gvec_st_evaluate_base_list_tz(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_tz, const double *s,
                                   const double *thetazeta, const char *var, const char *sel_deriv_s,
                                   const char *sel_deriv_f, double *result) {
  const double *dofs;
  const gvec_base *b = select_base_dofs(m, U, var, &dofs);
  int ds, df;
  select_derivs(sel_deriv_s, sel_deriv_f, &ds, &df);
  int modes = b->f.modes;
  double *fd = gvec_malloc(sizeof(double) * (size_t)modes), *y = gvec_malloc(sizeof(double) * (size_t)(n_tz > 0 ? n_tz : 1));
  for (int i = 0; i < n_s; i++) {
    gvec_sbase_evalDOF2D_s(&b->s, s[i], modes, ds, dofs, fd);
    gvec_fbase_evalDOF_xn(&b->f, n_tz, thetazeta, df, fd, y);
    for (int j = 0; j < n_tz; j++) result[i + (size_t)n_s * j] = y[j];
  }
  free(fd); free(y);
}

/* the 10 (radial dofs, Fourier derivative) combinations of the *_all routines, in output order */
static const int ALL_S[10] = {0, 1, 0, 0, 2, 1, 1, 0, 0, 0}; /* 0: Q_dofs, 1: dQ_ds_dofs, 2: dQ_dss_dofs */
static const int ALL_F[10] = {0, 0, DERIV_THET, DERIV_ZETA, 0, DERIV_THET, DERIV_ZETA, DERIV_THET_THET, DERIV_THET_ZETA,
                              DERIV_ZETA_ZETA};

static void radial_dofs3(const gvec_base *b, double s, const double *dofs, double *fd[3]) {
  int modes = b->f.modes;
  gvec_sbase_evalDOF2D_s(&b->s, s, modes, 0, dofs, fd[0]);
  gvec_sbase_evalDOF2D_s(&b->s, s, modes, DERIV_S, dofs, fd[1]);
  gvec_sbase_evalDOF2D_s(&b->s, s, modes, DERIV_S_S, dofs, fd[2]);
}

void gvec_st_evaluate_base_list_tz_all(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_tz, const double *s,
                                       const double *thetazeta, const char *var, double *const out[10]) {
  const double *dofs;
  const gvec_base *b = select_base_dofs(m, U, var, &dofs);
  size_t modes = (size_t)b->f.modes;
  double *buf = gvec_malloc(sizeof(double) * 3 * modes), *fd[3] = {buf, buf + modes, buf + 2 * modes};
  double *y = gvec_malloc(sizeof(double) * (size_t)(n_tz > 0 ? n_tz : 1));
  for (int i = 0; i < n_s; i++) {
    radial_dofs3(b, s[i], dofs, fd);
    for (int k = 0; k < 10; k++) {
      gvec_fbase_evalDOF_xn(&b->f, n_tz, thetazeta, ALL_F[k], fd[ALL_S[k]], y);
      for (int j = 0; j < n_tz; j++) out[k][i + (size_t)n_s * j] = y[j];
    }
  }
  free(buf); free(y);
}

void gvec_st_evaluate_base_list_stz_all(const gvec_mhd3d *m, const gvec_solvar *U, int n, const double *s,
                                        const double *thetazeta, const char *var, double *const out[10]) {
  const double *dofs;
  const gvec_base *b = select_base_dofs(m, U, var, &dofs);
  size_t modes = (size_t)b->f.modes;
  double *buf = gvec_malloc(sizeof(double) * 3 * modes), *fd[3] = {buf, buf + modes, buf + 2 * modes};
  for (int i = 0; i < n; i++) {
    radial_dofs3(b, s[i], dofs, fd);
    for (int k = 0; k < 10; k++) out[k][i] = gvec_fbase_evalDOF_x(&b->f, thetazeta + 2 * (size_t)i, ALL_F[k], fd[ALL_S[k]]);
  }
  free(buf);
}

void gvec_st_evaluate_base_tens(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_t, int n_z, const double *s,
                                const double *theta, const double *zeta, const char *var, const char *sel_deriv_s,
                                const char *sel_deriv_f, double *result) {
  const double *dofs;
  const gvec_base *b = select_base_dofs(m, U, var, &dofs);
  int ds, df;
  select_derivs(sel_deriv_s, sel_deriv_f, &ds, &df);
  size_t ntz = (size_t)n_t * (size_t)n_z;
  double *fd = gvec_malloc(sizeof(double) * (size_t)b->f.modes), *y = gvec_malloc(sizeof(double) * (ntz ? ntz : 1));
  gvec_fbase_tens_cache tc; /* the theta/zeta tables are the same for every s: built once (same numbers) */
  gvec_fbase_tens_cache_init(&b->f, n_t, n_z, theta, zeta, &tc);
  for (int i = 0; i < n_s; i++) {
    gvec_sbase_evalDOF2D_s(&b->s, s[i], b->f.modes, ds, dofs, fd);
    gvec_fbase_evalDOF_xn_tens_cached(&b->f, &tc, df, fd, y);
    for (size_t k = 0; k < ntz; k++) result[i + (size_t)n_s * k] = y[k];
  }
  gvec_fbase_tens_cache_free(&tc);
  free(fd); free(y);
}

void gvec_st_evaluate_base_tens_all(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_t, int n_z,
                                    const double *s, const double *theta, const double *zeta, const char *var,
                                    double *const out[10]) {
  const double *dofs;
  const gvec_base *b = select_base_dofs(m, U, var, &dofs);
  size_t modes = (size_t)b->f.modes, ntz = (size_t)n_t * (size_t)n_z;
  double *buf = gvec_malloc(sizeof(double) * 3 * modes), *fd[3] = {buf, buf + modes, buf + 2 * modes};
  double *y = gvec_malloc(sizeof(double) * (ntz ? ntz : 1));
  gvec_fbase_tens_cache tc; /* the theta/zeta tables are the same for every s and output: built once (same numbers) */
  gvec_fbase_tens_cache_init(&b->f, n_t, n_z, theta, zeta, &tc);
  for (int i = 0; i < n_s; i++) {
    radial_dofs3(b, s[i], dofs, fd);
    for (int k = 0; k < 10; k++) {
      gvec_fbase_evalDOF_xn_tens_cached(&b->f, &tc, ALL_F[k], fd[ALL_S[k]], y);
      for (size_t j = 0; j < ntz; j++) out[k][i + (size_t)n_s * j] = y[j];
    }
  }
  gvec_fbase_tens_cache_free(&tc);
  free(buf); free(y);
}

/* ------------------------------------------------------------------------------------------------ map */
/* Map auxiliaries for a list of points. The auxiliary of a point depends only on its zeta value (and do2), and pygvec
 * evaluates long lists with few distinct zeta values (every (rho, theta) of a grid repeats the zeta set). So each
 * distinct zeta (by its exact bits) is computed once and every point keeps an index: the struct a point reads is the
 * one gvec_hmap_init_aux gives for its zeta, as before, so results do not change. Saves one struct of about 400 bytes
 * per point (allocation, first-touch, writes) and the per-point cross and dot products. */
typedef struct {
  gvec_hmap_aux *u; /* distinct auxiliaries */
  int *idx;         /* (n) index into u per point */
} aux_set;
#define XV(s, i) (&(s).u[(s).idx[i]])

static aux_set new_auxvar(const gvec_mhd3d *m, int n, const double *zeta, int do2) {
  aux_set s;
  s.idx = gvec_malloc(sizeof(int) * (size_t)(n > 0 ? n : 1));
  int cap = 1024, nu = 0, ucap = 64;
  unsigned long long *key = gvec_malloc(sizeof(unsigned long long) * (size_t)cap);
  int *val = gvec_malloc(sizeof(int) * (size_t)cap);
  for (int k = 0; k < cap; k++) val[k] = -1;
  double *uz = gvec_malloc(sizeof(double) * (size_t)ucap);
  for (int i = 0; i < n; i++) {
    unsigned long long b;
    memcpy(&b, &zeta[i], sizeof b);
    size_t hk = (size_t)((b * 0x9E3779B97F4A7C15ULL) >> 32) & (size_t)(cap - 1);
    while (val[hk] >= 0 && key[hk] != b) hk = (hk + 1) & (size_t)(cap - 1);
    if (val[hk] < 0) {
      if (nu == ucap) { ucap *= 2; uz = gvec_realloc(uz, sizeof(double) * (size_t)ucap); }
      uz[nu] = zeta[i];
      key[hk] = b; val[hk] = nu++;
      if (2 * nu > cap) { /* grow the table and re-insert */
        int ncap = 2 * cap;
        unsigned long long *nk = gvec_malloc(sizeof(unsigned long long) * (size_t)ncap);
        int *nv = gvec_malloc(sizeof(int) * (size_t)ncap);
        for (int k = 0; k < ncap; k++) nv[k] = -1;
        for (int k = 0; k < cap; k++)
          if (val[k] >= 0) {
            size_t h2 = (size_t)((key[k] * 0x9E3779B97F4A7C15ULL) >> 32) & (size_t)(ncap - 1);
            while (nv[h2] >= 0) h2 = (h2 + 1) & (size_t)(ncap - 1);
            nk[h2] = key[k]; nv[h2] = val[k];
          }
        free(key); free(val);
        key = nk; val = nv; cap = ncap;
        hk = (size_t)((b * 0x9E3779B97F4A7C15ULL) >> 32) & (size_t)(cap - 1);
        while (key[hk] != b || val[hk] < 0) hk = (hk + 1) & (size_t)(cap - 1);
      }
    }
    s.idx[i] = val[hk];
  }
  s.u = gvec_malloc(sizeof(gvec_hmap_aux) * (size_t)(nu > 0 ? nu : 1));
  gvec_hmap_new_auxvar(&m->hmap, nu, uz, do2, s.u);
  free(key); free(val); free(uz);
  return s;
}
static void free_auxvar(aux_set *s) { free(s->u); free(s->idx); s->u = NULL; s->idx = NULL; }

/* e = a*d1 + b*d2: first product fused (fma(a, d1, b*d2)) */
static inline void lin2(double a, const double d1[3], double b, const double d2[3], double e[3]) {
  for (int k = 0; k < 3; k++) {
    double p = b * d2[k];
    GVEC_NOFUSE(p);
    e[k] = fma(a, d1[k], p);
  }
}

void gvec_st_evaluate_hmap(const gvec_mhd3d *m, int n, const double *const in[9], double *const out[4], int pw) {
  const double *X1 = in[0], *X2 = in[1], *zeta = in[2];
  aux_set xs = {NULL, NULL};
  if (!pw) xs = new_auxvar(m, n, zeta, 0);
  for (int i = 0; i < n; i++) {
    double d1[3], d2[3], d3[3], *c = out[0] + 3 * (size_t)i;
    if (pw) {
      double q[3] = {X1[i], X2[i], zeta[i]};
      gvec_hmap_eval(&m->hmap, q, c);
      gvec_hmap_get_dx_dqi(&m->hmap, q, d1, d2, d3);
    } else {
      gvec_hmap_eval_aux(&m->hmap, X1[i], X2[i], XV(xs, i), c);
      gvec_hmap_get_dx_dqi_aux(&m->hmap, X1[i], X2[i], XV(xs, i), d1, d2, d3);
    }
    lin2(in[3][i], d1, in[4][i], d2, out[1] + 3 * (size_t)i);
    lin2(in[5][i], d1, in[6][i], d2, out[2] + 3 * (size_t)i);
    double *ez = out[3] + 3 * (size_t)i;
    lin2(in[7][i], d1, in[8][i], d2, ez);
    for (int k = 0; k < 3; k++) ez[k] = ez[k] + d3[k];
  }
  free_auxvar(&xs);
}

void gvec_st_evaluate_hmap_only(const gvec_mhd3d *m, int n, const double *const in[3], double *const out[4], int pw) {
  const double *X1 = in[0], *X2 = in[1], *zeta = in[2];
  aux_set xs = {NULL, NULL};
  if (!pw) xs = new_auxvar(m, n, zeta, 0);
  for (int i = 0; i < n; i++) {
    size_t o = 3 * (size_t)i;
    if (pw) {
      double q[3] = {X1[i], X2[i], zeta[i]};
      gvec_hmap_eval(&m->hmap, q, out[0] + o);
      gvec_hmap_get_dx_dqi(&m->hmap, q, out[1] + o, out[2] + o, out[3] + o);
    } else {
      gvec_hmap_eval_aux(&m->hmap, X1[i], X2[i], XV(xs, i), out[0] + o);
      gvec_hmap_get_dx_dqi_aux(&m->hmap, X1[i], X2[i], XV(xs, i), out[1] + o, out[2] + o, out[3] + o);
    }
  }
  free_auxvar(&xs);
}

void gvec_st_evaluate_hmap_derivs(const gvec_mhd3d *m, int n, const double *const in[3], double *const out[6]) {
  aux_set xs = new_auxvar(m, n, in[2], 1);
  for (int i = 0; i < n; i++) {
    size_t o = 3 * (size_t)i;
    gvec_hmap_get_ddx_dqij_aux(&m->hmap, in[0][i], in[1][i], XV(xs, i), out[0] + o, out[1] + o, out[2] + o, out[3] + o,
                               out[4] + o, out[5] + o);
  }
  free_auxvar(&xs);
}

void gvec_st_evaluate_metric_derivs(const gvec_mhd3d *m, int n, const double *const in[21], double *const out[18]) {
  const gvec_hmap *h = &m->hmap;
  aux_set xs = new_auxvar(m, n, in[2], 1);
  for (int i = 0; i < n; i++) {
    const gvec_hmap_aux *x = XV(xs, i);
    double q1 = in[0][i], q2 = in[1][i];
    /* first derivatives (index 0: s, 1: t, 2: z) and second derivatives (ss, st, sz, tt, tz, zz) */
    double d[3][3] = {{in[3][i], in[4][i], 0.0}, {in[5][i], in[6][i], 0.0}, {in[7][i], in[8][i], 1.0}};
    double dd[6][3];
    for (int k = 0; k < 6; k++) { dd[k][0] = in[9 + 2 * k][i]; dd[k][1] = in[10 + 2 * k][i]; dd[k][2] = 0.0; }
    /* dd index of (a,b): ss=0 st=1 sz=2 tt=3 tz=4 zz=5 */
    static const int DD[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
#define GIJ(L, R) gvec_hmap_eval_gij_aux(h, (L)[0], (L)[1], (L)[2], q1, q2, (R)[0], (R)[1], (R)[2], x)
#define GIJDQ(L, R, V) gvec_hmap_eval_gij_dq_aux(h, (L)[0], (L)[1], (L)[2], q1, q2, (R)[0], (R)[1], (R)[2], (V)[0], (V)[1], (V)[2], x)
    /* metric components in output order: ss, st, sz, tt, tz, zz as (a,b) pairs */
    static const int AB[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
    for (int c = 0; c < 6; c++) {
      int a = AB[c][0], b = AB[c][1];
      for (int k = 0; k < 3; k++) { /* derivative direction s, t, z */
        double r;
        if (a == b) {
          /* dg_aa_dk = 2*g(dd_ak, d_a) + g_dq(d_a, d_a, d_k) */
          double g = GIJ(dd[DD[a][k]], d[a]);
          double gq = GIJDQ(d[a], d[a], d[k]);
          r = fma(2.0, g, gq);
        } else {
          /* dg_ab_dk = g(dd_ak, d_b) + g(d_a, dd_bk) + g_dq(d_a, d_b, d_k) */
          double g1 = GIJ(dd[DD[a][k]], d[b]);
          double g2 = GIJ(d[a], dd[DD[b][k]]);
          double gq = GIJDQ(d[a], d[b], d[k]);
          r = (g1 + g2) + gq;
        }
        out[c + 6 * k][i] = r;
      }
    }
#undef GIJ
#undef GIJDQ
  }
  free_auxvar(&xs);
}

void gvec_st_evaluate_jac_h_derivs(const gvec_mhd3d *m, int n, const double *const in[9], double *const out[3], int pw) {
  const double *X1 = in[0], *X2 = in[1], *zeta = in[2];
  aux_set xs = {NULL, NULL};
  if (!pw) xs = new_auxvar(m, n, zeta, 1);
  for (int i = 0; i < n; i++) {
    for (int k = 0; k < 3; k++) {
      double q3v = (k == 2) ? 1.0 : 0.0;
      if (pw) {
        double q[3] = {X1[i], X2[i], zeta[i]}, qv[3] = {in[3 + 2 * k][i], in[4 + 2 * k][i], q3v};
        out[k][i] = gvec_hmap_eval_Jh_dq(&m->hmap, q, qv);
      } else {
        out[k][i] = gvec_hmap_eval_Jh_dq_aux(&m->hmap, X1[i], X2[i], in[3 + 2 * k][i], in[4 + 2 * k][i], q3v, XV(xs, i));
      }
    }
  }
  free_auxvar(&xs);
}

/* ------------------------------------------------------------------------------------------------ profiles */
static const gvec_profile *select_profile(const gvec_mhd3d *m, const char *var) {
  char v[16];
  snprintf(v, sizeof v, "%s", var ? var : "");
  for (int n = (int)strlen(v); n > 0 && v[n - 1] == ' '; n--) v[n - 1] = '\0';
  if (strcmp(v, "iota") == 0) return &m->iota_profile;
  if (strcmp(v, "p") == 0) return &m->pres_profile;
  if (strcmp(v, "chi") == 0) return &m->chi_profile;
  if (strcmp(v, "Phi") == 0) return &m->Phi_profile;
  GVEC_ABORT(NULL, "ERROR: variable \"%s\" not recognized", v);
}

void gvec_st_evaluate_rho2_profile(const gvec_mhd3d *m, int n, const double *rho2, int deriv, const char *var,
                                   double *result) {
  const gvec_profile *p = select_profile(m, var);
  for (int i = 0; i < n; i++) result[i] = gvec_profile_eval_at_rho2(p, rho2[i], deriv);
}

void gvec_st_evaluate_profile(const gvec_mhd3d *m, int n, const double *rho, int deriv, const char *var,
                              double *result) {
  const gvec_profile *p = select_profile(m, var);
  for (int i = 0; i < n; i++) result[i] = gvec_profile_eval_at_rho(p, rho[i], deriv);
}

/* ------------------------------------------------------------------------------------------------ PEST angles */
/* NewtonRoot1D_FdF for FR(x) = x + LA(x, zeta), dFR = 1 + dLA/dtheta */
static void pest_frdfr(const gvec_fbase *fb, const double *LA, double zeta, double x, double F[2]) {
  double xz[2] = {x, zeta};
  F[0] = x + gvec_fbase_evalDOF_x(fb, xz, 0, LA);
  F[1] = 1.0 + gvec_fbase_evalDOF_x(fb, xz, DERIV_THET, LA);
}

static double bound_step(double dx, double x, double a, double b) {
  double t = b - x;
  dx = (dx < t) ? dx : t;           /* MIN(b-x, dx) */
  double l = -(x - a);
  return (dx > l) ? dx : l;          /* MAX(-(x-a), .) */
}

static double newton_pest(double tol, double a, double b, double maxstep, double xin, double F0, const gvec_fbase *fb,
                          const double *LA, double zeta) {
  double x = xin, dx = 0.0, F[2];
  int converged = 0;
  for (int iter = 1; iter <= 20; iter++) {
    pest_frdfr(fb, LA, zeta, x, F);
    dx = -((F[0] - F0) / F[1]);
    dx = bound_step(dx, x, a, b);
    if (fabs(dx) > maxstep) dx = dx / fabs(dx) * maxstep;
    GVEC_NOFUSE(dx);
    x = x + dx;
    converged = (fabs(dx) < tol) && (x >= a) && (x <= b);
    if (converged) break;
  }
  if (converged) return x;
  /* repeat with maxstep/10 and a little change in the initial condition */
  double t = fma(b - a, 0.01, xin);
  t = (a > t) ? a : t;
  x = (t < b) ? t : b;
  int iter;
  for (iter = 1; iter <= 200; iter++) {
    pest_frdfr(fb, LA, zeta, x, F);
    dx = -((F[0] - F0) / F[1]);
    dx = bound_step(dx, x, a, b);
    if (fabs(dx) > maxstep) dx = dx / fabs(dx) * 0.1 * maxstep;
    GVEC_NOFUSE(dx);
    x = x + dx;
    if ((fabs(dx) < tol) && (x >= a) && (x <= b)) return x;
  }
  fprintf(gvec_out, " Newton abs(dx)<tol %s%s %c\n", gvec_fmt_list_real(fabs(dx)), gvec_fmt_list_real(tol), fabs(dx) < tol ? 'T' : 'F');
  fprintf(gvec_out, " Newton x>a %s%s %c\n", gvec_fmt_list_real(x), gvec_fmt_list_real(a), x > a ? 'T' : 'F');
  fprintf(gvec_out, " Newton x<b %s%s %c\n", gvec_fmt_list_real(x), gvec_fmt_list_real(b), x < b ? 'T' : 'F');
  fprintf(gvec_out, " after iter %12d\n", iter - 1);
  GVEC_ABORT(NULL, "NewtonRoot1D_FdF not converged");
}

void gvec_find_pest_angles(int nrho, const gvec_fbase *fb, const double *LA, int tz_dim, const double *tz_pest,
                           double *out) {
  char a[16], b[16];
  fprintf(gvec_out, "Find pest angles via Newton on  nrho=%s times ntheta_zeta= %s points\n", ffmt_I(a, 8, nrho),
          ffmt_I(b, 8, tz_dim));
  gvec_progress_bar(0, nrho);
  for (int irho = 0; irho < nrho; irho++) {
    const double *la = LA + (size_t)fb->modes * irho;
    for (int j = 0; j < tz_dim; j++) {
      double theta_star = tz_pest[2 * (size_t)j], zeta = tz_pest[2 * (size_t)j + 1];
      double *o = out + 2 * ((size_t)j + (size_t)tz_dim * irho);
      o[0] = newton_pest(1.0e-12, theta_star - PI_, theta_star + PI_, 0.1 * PI_, theta_star, theta_star, fb, la, zeta);
      o[1] = zeta;
    }
    gvec_progress_bar(irho + 1, nrho);
  }
  fprintf(gvec_out, "...DONE.\n");
}

void gvec_st_find_pest_angles_2d(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, const double *s, int n_tz,
                                 const double *tz_pest, double *tz_out) {
  const gvec_base *b = &m->LA_base;
  size_t modes = (size_t)b->f.modes;
  double *LA = gvec_malloc(sizeof(double) * modes * (size_t)(n_s > 0 ? n_s : 1));
  for (int i = 0; i < n_s; i++) gvec_sbase_evalDOF2D_s(&b->s, s[i], b->f.modes, 0, U->LA, LA + modes * i);
  gvec_find_pest_angles(n_s, &b->f, LA, n_tz, tz_pest, tz_out);
  free(LA);
}
