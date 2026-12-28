#include "fbase.h"
#include "ffmt.h"
#include "gemm.h"
#include "gvec_gpu.h"
#include "gvec_util.h"
#include "linalg.h"
#include "vecmath.h"
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

static const double TWOPI = 2.0 * 3.14159265358979323846264338327950288; /* 2.0_wp*ACOS(-1.0_wp) */

#define XM(f, i) (f)->Xmn[2 * (i)]
#define XN(f, i) (f)->Xmn[2 * (i) + 1]
/* base1D_IPthet(mIP, d, k): 1-based mIP, d, k */
#define B1T(f, a, mIP, d, k) (a)[((mIP) - 1) + (f)->mn_nyq[0] * (((d) - 1) + 2 * ((k) - 1))]
/* base1D_IPzeta(d, n, nIP): n in -n_max..n_max */
#define B1Z(f, a, d, n, nIP) (a)[((d) - 1) + 2 * (((n) + (f)->mn_max[1]) + (2 * (f)->mn_max[1] + 1) * ((nIP) - 1))]

static int fbase_test_called = 0;

void gvec_fbase_init(gvec_fbase *f, const int mn_max[2], const int mn_nyq[2], int nfp, const char *sin_cos,
                     int exclude_mn_zero) {
  memset(f, 0, sizeof *f);
  /* Fortran prints the banner only while the module flag test_called is .FALSE.; fBase_test sets it on the first
   * init and (with testlevel<=0) never resets it, so only the first fBase of a process is announced. */
  int banner = !fbase_test_called;
  if (banner) { /* '(4X,A,2(A,I6," , ",I6),A,I4,A,L2,A)' (the "\n" is a newline with -fbackslash) */
    char a[8], b[8], c[8], d[8], e[8], l[4];
    fprintf(gvec_out, "    INIT fBase type: mn_max= (%s , %s ), mn_nyq = %s , %s )\n      nfp    = %s exclude_mn_zero = %s ,  sin/cos : %s ...\n",
            ffmt_I(a, 6, mn_max[0]), ffmt_I(b, 6, mn_max[1]), ffmt_I(c, 6, mn_nyq[0]), ffmt_I(d, 6, mn_nyq[1]),
            ffmt_I(e, 4, nfp), ffmt_L(l, 2, exclude_mn_zero), sin_cos);
  }
  if (mn_nyq[0] < 2 * mn_max[0] + 1) {
    long ii = mn_nyq[0]; double rr = mn_max[0];
    gvec_abort_at(__FILE__, __LINE__, "InvalidParameterError", &ii, &rr, "error in fBase: mn_nyq in theta should be >= 2*mn_max(1)+1!");
  }
  if (mn_nyq[1] < 2 * mn_max[1] + 1) {
    long ii = mn_nyq[1]; double rr = mn_max[1];
    gvec_abort_at(__FILE__, __LINE__, "InvalidParameterError", &ii, &rr, "error in fBase: mn_nyq in zeta should be >= 2*mn_max(2)+1!");
  }
  f->mn_max[0] = mn_max[0]; f->mn_max[1] = mn_max[1];
  f->mn_nyq[0] = mn_nyq[0]; f->mn_nyq[1] = mn_nyq[1];
  f->mn_IP = mn_nyq[0] * mn_nyq[1];
  f->nfp = nfp;
  f->exclude_mn_zero = exclude_mn_zero;
  if (strstr(sin_cos, "_sin_")) f->sin_cos = FB_SIN;
  else if (strstr(sin_cos, "_cos_")) f->sin_cos = FB_COS;
  else if (strstr(sin_cos, "_sincos_")) f->sin_cos = FB_SINCOS;
  else GVEC_ABORT("InvalidParameterError", "error in fBase: sin/cos not correctly specified, should be either _SIN_, _COS_ or _SINCOS_");
  int m_max = mn_max[0], n_max = mn_max[1], m_nyq = mn_nyq[0], n_nyq = mn_nyq[1];
  int excl = exclude_mn_zero ? 1 : 0;
  int modes_sin = n_max + m_max * (2 * n_max + 1);
  int modes_cos = (n_max + 1) - excl + m_max * (2 * n_max + 1);
  switch (f->sin_cos) {
    case FB_SIN: f->modes = modes_sin; f->sin_range[0] = 0; f->sin_range[1] = modes_sin; f->mTotal1D = m_max + 1; break;
    case FB_COS: f->modes = modes_cos; f->cos_range[0] = 0; f->cos_range[1] = modes_cos; f->mTotal1D = m_max + 1; break;
    default:
      f->modes = modes_sin + modes_cos;
      f->sin_range[0] = 0; f->sin_range[1] = modes_sin;
      f->cos_range[0] = modes_sin; f->cos_range[1] = f->modes;
      f->mTotal1D = 2 * (m_max + 1);
  }
  int modes = f->modes, mIP_ = f->mn_IP, mT = f->mTotal1D, nT = 2 * n_max + 1;
  f->Xmn = gvec_calloc((size_t)2 * modes, sizeof(int));
  f->zero_odd_even = gvec_calloc((size_t)modes, sizeof(int));
  f->snorm_base = gvec_calloc((size_t)modes, sizeof(double));
  f->x_IP = gvec_calloc((size_t)2 * mIP_, sizeof(double));
  f->thet_IP = gvec_calloc((size_t)m_nyq, sizeof(double));
  f->zeta_IP = gvec_calloc((size_t)n_nyq, sizeof(double));
  f->base_IP = gvec_calloc((size_t)mIP_ * modes, sizeof(double));
  f->base_dthet_IP = gvec_calloc((size_t)mIP_ * modes, sizeof(double));
  f->base_dzeta_IP = gvec_calloc((size_t)mIP_ * modes, sizeof(double));
  f->base1D_IPthet = gvec_calloc((size_t)m_nyq * 2 * mT, sizeof(double));
  f->base1D_dthet_IPthet = gvec_calloc((size_t)m_nyq * 2 * mT, sizeof(double));
  f->base1D_IPzeta = gvec_calloc((size_t)2 * nT * n_nyq, sizeof(double));
  f->base1D_dzeta_IPzeta = gvec_calloc((size_t)2 * nT * n_nyq, sizeof(double));
  int iMode = 0;
  if (f->sin_range[1] - f->sin_range[0] == modes_sin) {
    for (int n = 1; n <= n_max; n++, iMode++) { XM(f, iMode) = 0; XN(f, iMode) = n * nfp; }
    for (int m = 1; m <= m_max; m++)
      for (int n = -n_max; n <= n_max; n++, iMode++) { XM(f, iMode) = m; XN(f, iMode) = n * nfp; }
  }
  f->mn_zero_mode = -1;
  if (f->cos_range[1] - f->cos_range[0] == modes_cos) {
    if (excl == 0) f->mn_zero_mode = iMode + 1; /* Fortran 1-based index */
    for (int n = excl; n <= n_max; n++, iMode++) { XM(f, iMode) = 0; XN(f, iMode) = n * nfp; }
    for (int m = 1; m <= m_max; m++)
      for (int n = -n_max; n <= n_max; n++, iMode++) { XM(f, iMode) = m; XN(f, iMode) = n * nfp; }
  }
  if (iMode != modes) GVEC_ABORT(NULL, " Problem in Xmn ");
  for (int i = 0; i < modes; i++) {
    int m = XM(f, i), n = XN(f, i);
    if (m == 0) f->zero_odd_even[i] = (n == 0) ? MN_ZERO : M_ZERO;
    else if (m % 2 == 0) f->zero_odd_even[i] = M_EVEN;
    else f->zero_odd_even[i] = (m == 1) ? M_ODD_FIRST : M_ODD;
    f->snorm_base[i] = (m == 0 && n == 0) ? 1.0 / (TWOPI * TWOPI) : 2.0 / (TWOPI * TWOPI);
  }
  f->d_thet = TWOPI / (double)m_nyq;
  f->d_zeta = TWOPI / (double)(n_nyq * nfp);
  for (int i = 1; i <= m_nyq; i++) f->thet_IP[i - 1] = ((double)i - 0.5) * f->d_thet;
  for (int i = 1; i <= n_nyq; i++) f->zeta_IP[i - 1] = ((double)i - 0.5) * f->d_zeta;
  int k = 0;
  for (int nI = 0; nI < n_nyq; nI++)
    for (int mI = 0; mI < m_nyq; mI++, k++) { f->x_IP[2 * k] = f->thet_IP[mI]; f->x_IP[2 * k + 1] = f->zeta_IP[nI]; }
  f->d_zeta = f->d_zeta * (double)nfp;
  for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) {
    double mm = (double)XM(f, i), nn = (double)XN(f, i);
    for (int p = 0; p < mIP_; p++) {
      size_t o = (size_t)p + (size_t)mIP_ * i;
      f->base_IP[o] = sin(mm * f->x_IP[2 * p] - nn * f->x_IP[2 * p + 1]);
      f->base_dthet_IP[o] = mm * cos(mm * f->x_IP[2 * p] - nn * f->x_IP[2 * p + 1]);
      f->base_dzeta_IP[o] = -nn * cos(mm * f->x_IP[2 * p] - nn * f->x_IP[2 * p + 1]);
    }
  }
  for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) {
    double mm = (double)XM(f, i), nn = (double)XN(f, i);
    for (int p = 0; p < mIP_; p++) {
      size_t o = (size_t)p + (size_t)mIP_ * i;
      f->base_IP[o] = cos(mm * f->x_IP[2 * p] - nn * f->x_IP[2 * p + 1]);
      f->base_dthet_IP[o] = -mm * sin(mm * f->x_IP[2 * p] - nn * f->x_IP[2 * p + 1]);
      f->base_dzeta_IP[o] = nn * sin(mm * f->x_IP[2 * p] - nn * f->x_IP[2 * p + 1]);
    }
  }
  if (f->sin_cos == FB_SIN || f->sin_cos == FB_SINCOS)
    for (int m = 0; m <= m_max; m++) {
      double mm = (double)m;
      for (int mI = 1; mI <= m_nyq; mI++) {
        double xm = f->thet_IP[mI - 1];
        B1T(f, f->base1D_IPthet, mI, 1, 1 + m) = sin(mm * xm);
        B1T(f, f->base1D_IPthet, mI, 2, 1 + m) = -cos(mm * xm);
        B1T(f, f->base1D_dthet_IPthet, mI, 1, 1 + m) = mm * cos(mm * xm);
        B1T(f, f->base1D_dthet_IPthet, mI, 2, 1 + m) = mm * sin(mm * xm);
      }
    }
  if (f->sin_cos == FB_COS || f->sin_cos == FB_SINCOS) {
    int off = mT - (m_max + 1);
    for (int m = 0; m <= m_max; m++) {
      double mm = (double)m;
      for (int mI = 1; mI <= m_nyq; mI++) {
        double xm = f->thet_IP[mI - 1];
        B1T(f, f->base1D_IPthet, mI, 1, off + 1 + m) = cos(mm * xm);
        B1T(f, f->base1D_IPthet, mI, 2, off + 1 + m) = sin(mm * xm);
        B1T(f, f->base1D_dthet_IPthet, mI, 1, off + 1 + m) = -mm * sin(mm * xm);
        B1T(f, f->base1D_dthet_IPthet, mI, 2, off + 1 + m) = mm * cos(mm * xm);
      }
    }
  }
  {
    /* contiguous temporaries so that gcc vectorizes the trig calls like gfortran does (libmvec) */
    double *c1 = gvec_malloc(sizeof(double) * (size_t)n_nyq), *s1 = gvec_malloc(sizeof(double) * (size_t)n_nyq);
    double *c2 = gvec_malloc(sizeof(double) * (size_t)n_nyq), *s2 = gvec_malloc(sizeof(double) * (size_t)n_nyq);
    for (int n = -n_max; n <= n_max; n++) {
      double nn = (double)(n * nfp);
      const double *z = f->zeta_IP;
      for (int j = 0; j < n_nyq; j++) {
        c1[j] = cos(nn * z[j]);
        s1[j] = sin(nn * z[j]);
        s2[j] = -nn * sin(nn * z[j]);
        c2[j] = nn * cos(nn * z[j]);
      }
      for (int nI = 1; nI <= n_nyq; nI++) {
        B1Z(f, f->base1D_IPzeta, 1, n, nI) = c1[nI - 1];
        B1Z(f, f->base1D_IPzeta, 2, n, nI) = s1[nI - 1];
        B1Z(f, f->base1D_dzeta_IPzeta, 1, n, nI) = s2[nI - 1];
        B1Z(f, f->base1D_dzeta_IPzeta, 2, n, nI) = c2[nI - 1];
      }
    }
    free(c1); free(s1); free(c2); free(s2);
  }
  if (gvec_fbase_fast_zeta_requested()) {
    /* folded zeta transform: rows of base1D_*zeta at the first ceil(n_nyq/2) points, n >= 0 only. Parity in n:
     * the cos-type row (d=1) is even, the sin-type row (d=2) odd, for the basis and its zeta derivative. Parity
     * under zeta -> 2pi/nfp - zeta: basis cos even / sin odd, derivative (-n sin, n cos) odd / even. */
    int h = (n_nyq + 1) / 2;
    f->zf_h = h;
    f->zf_p[0][0] = 1; f->zf_p[0][1] = -1;
    f->zf_p[1][0] = -1; f->zf_p[1][1] = 1;
    for (int kk = 0; kk < 2; kk++) {
      const double *src = kk == 0 ? f->base1D_IPzeta : f->base1D_dzeta_IPzeta;
      double *F1 = gvec_malloc(sizeof(double) * (size_t)(n_max + 1) * h);
      double *F2 = gvec_malloc(sizeof(double) * (size_t)(n_max > 0 ? n_max : 1) * h);
      for (int j = 0; j < h; j++) {
        for (int n = 0; n <= n_max; n++) F1[n + (size_t)(n_max + 1) * j] = B1Z(f, src, 1, n, j + 1);
        for (int n = 1; n <= n_max; n++) F2[(n - 1) + (size_t)n_max * j] = B1Z(f, src, 2, n, j + 1);
      }
      f->zf_F[kk][0] = F1;
      f->zf_F[kk][1] = F2;
    }
  }
  if (banner) {
    fprintf(gvec_out, "    ... DONE\n");
    fbase_test_called = 1;
  }
}

/* ------------------------------------------------------------------------------------------------ shared cache */
typedef struct fb_entry {
  int key[8];
  int refs;
  size_t bytes;
  unsigned long last_use;
  gvec_fbase master; /* owns the arrays */
  struct fb_entry *next;
} fb_entry;
static fb_entry *fb_cache = NULL;
static unsigned long fb_clock = 0;
static pthread_mutex_t fb_lock = PTHREAD_MUTEX_INITIALIZER;

static size_t fb_bytes(const gvec_fbase *f) {
  size_t m = (size_t)f->modes, ip = (size_t)f->mn_IP, mT = (size_t)f->mTotal1D, nT = 2 * (size_t)f->mn_max[1] + 1;
  return sizeof(int) * 3 * m + sizeof(double) * (m + 2 * ip + (size_t)f->mn_nyq[0] + (size_t)f->mn_nyq[1] + 3 * ip * m +
                                                 4 * (size_t)f->mn_nyq[0] * mT + 4 * nT * (size_t)f->mn_nyq[1]);
}

static size_t fb_keep_limit(void) {
  const char *s = getenv("GVEC_FBASE_CACHE_MB");
  long mb = s && *s ? atol(s) : 512;
  return mb > 0 ? (size_t)mb << 20 : 0;
}

/* drop unused entries, least recently used first, until the unused ones fit into the limit (lock held) */
static void fb_trim(void) {
  size_t limit = fb_keep_limit();
  for (;;) {
    size_t unused = 0;
    fb_entry *old = NULL;
    for (fb_entry *e = fb_cache; e; e = e->next)
      if (e->refs == 0) { unused += e->bytes; if (!old || e->last_use < old->last_use) old = e; }
    if (!old || unused <= limit) return;
    for (fb_entry **p = &fb_cache; *p; p = &(*p)->next)
      if (*p == old) { *p = old->next; break; }
    gvec_fbase_free(&old->master);
    free(old);
  }
}

void gvec_fbase_init_cached(gvec_fbase *f, const int mn_max[2], const int mn_nyq[2], int nfp, const char *sin_cos,
                            int exclude_mn_zero) {
  int sc = strstr(sin_cos, "_sin_") ? FB_SIN : strstr(sin_cos, "_cos_") ? FB_COS : strstr(sin_cos, "_sincos_") ? FB_SINCOS : 0;
  if (!sc) { gvec_fbase_init(f, mn_max, mn_nyq, nfp, sin_cos, exclude_mn_zero); return; } /* aborts as before */
  int key[8] = {mn_max[0], mn_max[1], mn_nyq[0], mn_nyq[1], nfp, sc, exclude_mn_zero ? 1 : 0,
                gvec_fbase_fast_zeta_requested()};
  pthread_mutex_lock(&fb_lock);
  fb_entry *e = fb_cache;
  while (e && memcmp(e->key, key, sizeof key)) e = e->next;
  if (!e) {
    /* first use: the normal init (same banner and checks); an abort leaves the cache unchanged */
    pthread_mutex_unlock(&fb_lock);
    gvec_fbase master;
    gvec_fbase_init(&master, mn_max, mn_nyq, nfp, sin_cos, exclude_mn_zero);
    pthread_mutex_lock(&fb_lock);
    e = gvec_calloc(1, sizeof *e);
    memcpy(e->key, key, sizeof key);
    e->master = master;
    e->bytes = fb_bytes(&master);
    e->next = fb_cache;
    fb_cache = e;
  }
  e->refs++;
  e->last_use = ++fb_clock;
  *f = e->master;
  f->shared = e;
  pthread_mutex_unlock(&fb_lock);
}

void gvec_fbase_free(gvec_fbase *f) {
  gvec_gpu_forget(f);
  if (f->shared) {
    pthread_mutex_lock(&fb_lock);
    fb_entry *e = (fb_entry *)f->shared;
    e->refs--;
    fb_trim();
    pthread_mutex_unlock(&fb_lock);
    memset(f, 0, sizeof *f);
    return;
  }
  free(f->Xmn); free(f->zero_odd_even); free(f->snorm_base); free(f->x_IP); free(f->thet_IP); free(f->zeta_IP);
  free(f->base_IP); free(f->base_dthet_IP); free(f->base_dzeta_IP);
  free(f->base1D_IPthet); free(f->base1D_dthet_IPthet); free(f->base1D_IPzeta); free(f->base1D_dzeta_IPzeta);
  for (int kk = 0; kk < 2; kk++) { free(f->zf_F[kk][0]); free(f->zf_F[kk][1]); }
  memset(f, 0, sizeof *f);
}

int gvec_fbase_fast_zeta_requested(void) {
  const char *s = getenv("GVEC_FAST_ZETA");
  return s && *s && strcmp(s, "0") != 0;
}

/* ------------------------------------------------------------------------------------------------ folded zeta */
/* per-thread scratch for the folded transforms (called millions of times; no allocation per call) */
static double *zf_scratch(size_t n) {
  static __thread double *buf = NULL;
  static __thread size_t cap = 0;
  if (n > cap) { free(buf); buf = gvec_malloc(sizeof(double) * n); cap = n; }
  return buf;
}

/* y(m, n_nyq) = Ct(m, 2*nT) * bz(2*nT, n_nyq), Ct column c = (d-1) + 2*(n+n_max) (as the NN product in evalDOF_IP) */
static void zfold_eval(const gvec_fbase *f, int kk, int m, const double *Ct, double *y) {
  int n_max = f->mn_max[1], N = f->mn_nyq[1], h = f->zf_h, n1 = n_max + 1;
  double *w = zf_scratch((size_t)m * ((size_t)n1 + n_max + 2 * (size_t)h));
  double *E = w, *O = E + (size_t)m * n1, *P = O + (size_t)m * n_max, *Q = P + (size_t)m * h;
#define CT(i, d, n) Ct[(i) + (size_t)m * (((d) - 1) + 2 * ((n) + n_max))]
  for (int i = 0; i < m; i++) E[i] = CT(i, 1, 0);
  for (int n = 1; n <= n_max; n++)
    for (int i = 0; i < m; i++) {
      E[i + (size_t)m * n] = CT(i, 1, n) + CT(i, 1, -n);
      O[i + (size_t)m * (n - 1)] = CT(i, 2, n) - CT(i, 2, -n);
    }
#undef CT
  gvec_gemm_nn(m, h, n1, E, m, f->zf_F[kk][0], n1, P, m);
  if (n_max > 0) gvec_gemm_nn(m, h, n_max, O, m, f->zf_F[kk][1], n_max, Q, m);
  else memset(Q, 0, sizeof(double) * (size_t)m * h);
  double p1 = f->zf_p[kk][0], p2 = f->zf_p[kk][1];
  for (int j = 0; j < h; j++) {
    const double *Pj = P + (size_t)m * j, *Qj = Q + (size_t)m * j;
    double *y1 = y + (size_t)m * j, *y2 = y + (size_t)m * (N - 1 - j);
    for (int i = 0; i < m; i++) y1[i] = Pj[i] + Qj[i];
    if (N - 1 - j != j)
      for (int i = 0; i < m; i++) y2[i] = p1 * Pj[i] + p2 * Qj[i];
  }
}

/* Ct(m, 2*nT) = y(m, n_nyq) * bz(2*nT, n_nyq)^T (as the NT product in projectIPtoDOF) */
static void zfold_proj(const gvec_fbase *f, int kk, int m, const double *y, double *Ct) {
  int n_max = f->mn_max[1], N = f->mn_nyq[1], h = f->zf_h, n1 = n_max + 1;
  double *w = zf_scratch((size_t)m * (2 * (size_t)h + n1 + n_max));
  double *Ys = w, *Ya = Ys + (size_t)m * h, *C1 = Ya + (size_t)m * h, *C2 = C1 + (size_t)m * n1;
  for (int j = 0; j < h; j++) {
    const double *y1 = y + (size_t)m * j, *y2 = y + (size_t)m * (N - 1 - j);
    double *s = Ys + (size_t)m * j, *a = Ya + (size_t)m * j;
    if (N - 1 - j != j)
      for (int i = 0; i < m; i++) { s[i] = y1[i] + y2[i]; a[i] = y1[i] - y2[i]; }
    else
      for (int i = 0; i < m; i++) { s[i] = y1[i]; a[i] = y1[i]; } /* middle point of an odd grid: counted once */
  }
  const double *Y1 = f->zf_p[kk][0] > 0 ? Ys : Ya, *Y2 = f->zf_p[kk][1] > 0 ? Ys : Ya;
  gvec_gemm_nt(m, n1, h, Y1, m, f->zf_F[kk][0], n1, C1, m);
  if (n_max > 0) gvec_gemm_nt(m, n_max, h, Y2, m, f->zf_F[kk][1], n_max, C2, m);
#define CT(i, d, n) Ct[(i) + (size_t)m * (((d) - 1) + 2 * ((n) + n_max))]
  for (int i = 0; i < m; i++) { CT(i, 1, 0) = C1[i]; CT(i, 2, 0) = 0.0; }
  for (int n = 1; n <= n_max; n++)
    for (int i = 0; i < m; i++) {
      double c1 = C1[i + (size_t)m * n], c2 = C2[i + (size_t)m * (n - 1)];
      CT(i, 1, n) = c1; CT(i, 1, -n) = c1;
      CT(i, 2, n) = c2; CT(i, 2, -n) = -c2;
    }
#undef CT
}

int gvec_fbase_same(const gvec_fbase *a, const gvec_fbase *b, int cond[5]) {
  int c[5];
  c[0] = a->mn_max[0] == b->mn_max[0] && a->mn_max[1] == b->mn_max[1];
  c[1] = a->nfp == b->nfp;
  c[2] = a->modes == b->modes;
  c[3] = a->sin_cos == b->sin_cos;
  c[4] = (a->exclude_mn_zero != 0) == (b->exclude_mn_zero != 0);
  if (cond) memcpy(cond, c, sizeof c);
  return c[0] && c[1] && c[2] && c[3] && c[4];
}

/* one simple loop per (sin/cos, derivative) case, like the Fortran array expressions, so that gcc vectorizes
 * the trig calls in the same way (libmvec) */
#define EVAL_LOOP(EXPR)                                                     \
  for (int p = 0; p < np; p++) {                                            \
    double a = mm * xn[2 * p] - nn * xn[2 * p + 1];                         \
    o[p] = (EXPR);                                                          \
  }
/* noipa (no inlining, no constant-propagation clone): gfortran calls eval_xn through the type-bound procedure table, so np is never a compile-time
 * constant there. Inlined with np=1 (evalDOF_x), gcc would vectorize over the modes with libmvec sin/cos
 * instead of calling the scalar libm functions, which round differently. */
__attribute__((noipa)) void gvec_fbase_eval_xn(const gvec_fbase *f, int deriv, int np, const double *xn, double *bx) {
  if (deriv != 0 && deriv != DERIV_THET && deriv != DERIV_ZETA && deriv != DERIV_THET_THET &&
      deriv != DERIV_THET_ZETA && deriv != DERIV_ZETA_ZETA)
    GVEC_ABORT(NULL, "fbase_evalDOF_IP: derivative must be 0,DERIV_THET,_ZETA,_THET_THET,_THET_ZETA,_ZETA_ZETA!");
  for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) {
    int m = XM(f, i), n = XN(f, i);
    double mm = (double)m, nn = (double)n, *o = bx + (size_t)np * i;
    double cmm = (double)(m * m), cmn = (double)(m * n), cnn = (double)(n * n);
    switch (deriv) {
      case 0: EVAL_LOOP(sin(a)) break;
      case DERIV_THET: EVAL_LOOP(mm * cos(a)) break;
      case DERIV_ZETA: EVAL_LOOP(-nn * cos(a)) break;
      case DERIV_THET_THET: EVAL_LOOP(-cmm * sin(a)) break;
      case DERIV_THET_ZETA: EVAL_LOOP(cmn * sin(a)) break;
      case DERIV_ZETA_ZETA: EVAL_LOOP(-cnn * sin(a)) break;
    }
  }
  for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) {
    int m = XM(f, i), n = XN(f, i);
    double mm = (double)m, nn = (double)n, *o = bx + (size_t)np * i;
    double cmm = (double)(m * m), cmn = (double)(m * n), cnn = (double)(n * n);
    switch (deriv) {
      case 0: EVAL_LOOP(cos(a)) break;
      case DERIV_THET: EVAL_LOOP(-mm * sin(a)) break;
      case DERIV_ZETA: EVAL_LOOP(nn * sin(a)) break;
      case DERIV_THET_THET: EVAL_LOOP(-cmm * cos(a)) break;
      case DERIV_THET_ZETA: EVAL_LOOP(cmn * cos(a)) break;
      case DERIV_ZETA_ZETA: EVAL_LOOP(-cnn * cos(a)) break;
    }
  }
}
#undef EVAL_LOOP

double gvec_fbase_evalDOF_x(const gvec_fbase *f, const double x[2], int deriv, const double *DOFs) {
  double *bx = gvec_malloc(sizeof(double) * (size_t)f->modes);
  gvec_fbase_eval_xn(f, deriv, 1, x, bx);
  double y = gvec_fdot(f->modes, bx, 1, DOFs, 1); /* DOT_PRODUCT */
  free(bx);
  return y;
}

void gvec_fbase_evalDOF_xn(const gvec_fbase *f, int np, const double *xn, int deriv, const double *DOFs, double *y) {
  double *bx = gvec_malloc(sizeof(double) * (size_t)np * (size_t)f->modes);
  gvec_fbase_eval_xn(f, deriv, np, xn, bx);
  double one = 1.0, zero = 0.0;
  int inc = 1, modes = f->modes;
  dgemv_("N", &np, &modes, &one, bx, &np, DOFs, &inc, &zero, y, &inc, 1);
  free(bx);
}

/* Amn(1:mTotal1D, -n_max:n_max) from DOFs */
static void dofs_to_Amn(const gvec_fbase *f, const double *DOFs, double *Amn) {
  int mT = f->mTotal1D, n_max = f->mn_max[1], off = mT - (f->mn_max[0] + 1);
#define AMN(r, n) Amn[((r) - 1) + (size_t)mT * ((n) + n_max)]
  for (int n = -n_max; n <= 0; n++) { AMN(1, n) = 0.0; if (off > 0) AMN(off + 1, n) = 0.0; }
  for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) AMN(1 + XM(f, i), XN(f, i) / f->nfp) = DOFs[i];
  for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) AMN(off + 1 + XM(f, i), XN(f, i) / f->nfp) = DOFs[i];
#undef AMN
}

static void eval1d_thet(const gvec_fbase *f, int deriv, int nt, const double *th, double *b) {
  int m_max = f->mn_max[0];
#define B(i, d, k) b[(i) + (size_t)nt * (((d) - 1) + 2 * ((k) - 1))]
  if (f->sin_cos == FB_SIN || f->sin_cos == FB_SINCOS)
    for (int m = 0; m <= m_max; m++) {
      double mm = (double)m;
      for (int i = 0; i < nt; i++) {
        double x = th[i];
        if (deriv == 0) { B(i, 1, 1 + m) = sin(mm * x); B(i, 2, 1 + m) = -cos(mm * x); }
        else if (deriv == 1) { B(i, 1, 1 + m) = mm * cos(mm * x); B(i, 2, 1 + m) = mm * sin(mm * x); }
        else { B(i, 1, 1 + m) = -mm * mm * sin(mm * x); B(i, 2, 1 + m) = mm * mm * cos(mm * x); }
      }
    }
  if (f->sin_cos == FB_COS || f->sin_cos == FB_SINCOS) {
    int o = f->mTotal1D - (m_max + 1);
    for (int m = 0; m <= m_max; m++) {
      double mm = (double)m;
      for (int i = 0; i < nt; i++) {
        double x = th[i];
        if (deriv == 0) { B(i, 1, o + 1 + m) = cos(mm * x); B(i, 2, o + 1 + m) = sin(mm * x); }
        else if (deriv == 1) { B(i, 1, o + 1 + m) = -mm * sin(mm * x); B(i, 2, o + 1 + m) = mm * cos(mm * x); }
        else { B(i, 1, o + 1 + m) = -mm * mm * cos(mm * x); B(i, 2, o + 1 + m) = -mm * mm * sin(mm * x); }
      }
    }
  }
#undef B
}

static void eval1d_zeta(const gvec_fbase *f, int deriv, int nz, const double *ze, double *b) {
  int n_max = f->mn_max[1], nT = 2 * n_max + 1;
  for (int n = -n_max; n <= n_max; n++) {
    double nn = (double)(n * f->nfp);
    for (int j = 0; j < nz; j++) {
      double x = ze[j], *p = b + 2 * ((n + n_max) + (size_t)nT * j);
      if (deriv == 0) { p[0] = cos(nn * x); p[1] = sin(nn * x); }
      else if (deriv == 1) { p[0] = -nn * sin(nn * x); p[1] = nn * cos(nn * x); }
      else { p[0] = -nn * nn * cos(nn * x); p[1] = -nn * nn * sin(nn * x); }
    }
  }
}

static void dgemm_nn(int sza1, int szb1, int szb2, const double *A, const double *B, double *Y) {
  /* __DGEMM_NN(Y,sza1,sza2,A,szb1,szb2,B): DGEMM('N','N',sza1,szb2,szb1,1,A,sza1,B,szb1,0,Y,sza1) */
  /* gvec_gemm_nn is bit-identical to the netlib DGEMM call (see gemm.c) */
  gvec_gemm_nn(sza1, szb2, szb1, A, sza1, B, szb1, Y, sza1);
}

/* The 1D tables of the tensor evaluation, in their own non-inlined functions so that the trig code (vectorised
 * libmvec or scalar libm) is generated once, the same for every caller: the cached tables of
 * gvec_fbase_tens_cache_init are then bit-identical to the ones gvec_fbase_evalDOF_xn_tens builds per call. */
__attribute__((noinline)) static void tens_table_thet(const gvec_fbase *f, int dt, int nthet, const double *thet, double *bt) {
  eval1d_thet(f, dt, nthet, thet, bt);
}
__attribute__((noinline)) static void tens_table_zeta(const gvec_fbase *f, int dz, int nzeta, const double *zeta, double *bz) {
  eval1d_zeta(f, dz, nzeta, zeta, bz);
}
static void tens_derivs(int deriv, int *dt, int *dz) {
  switch (deriv) {
    case 0: *dt = 0; *dz = 0; break;
    case DERIV_THET: *dt = 1; *dz = 0; break;
    case DERIV_ZETA: *dt = 0; *dz = 1; break;
    case DERIV_THET_THET: *dt = 2; *dz = 0; break;
    case DERIV_THET_ZETA: *dt = 1; *dz = 1; break;
    case DERIV_ZETA_ZETA: *dt = 0; *dz = 2; break;
    default: GVEC_ABORT(NULL, "fbase_evalDOF_xn_tens: derivative must be 0,DERIV_THET,_ZETA,_THET_THET,_THET_ZETA,_ZETA_ZETA!");
  }
}
/* y(nthet, nzeta) from the tables bt (nthet, 2, mT) and bz (2, nT, nzeta) */
static void tens_core(const gvec_fbase *f, int nthet, int nzeta, const double *bt, const double *bz, const double *DOFs,
                      double *y) {
  int mT = f->mTotal1D, nT = 2 * f->mn_max[1] + 1;
  double *Amn = gvec_malloc(sizeof(double) * (size_t)mT * nT);
  double *Ct = gvec_malloc(sizeof(double) * (size_t)nthet * 2 * nT);
  dofs_to_Amn(f, DOFs, Amn);
  dgemm_nn(2 * nthet, mT, nT, bt, Amn, Ct);
  dgemm_nn(nthet, 2 * nT, nzeta, Ct, bz, y);
  free(Amn); free(Ct);
}

void gvec_fbase_evalDOF_xn_tens(const gvec_fbase *f, int nthet, int nzeta, const double *thet, const double *zeta,
                                int deriv, const double *DOFs, double *y) {
  int mT = f->mTotal1D, nT = 2 * f->mn_max[1] + 1, dt, dz;
  tens_derivs(deriv, &dt, &dz);
  double *bt = gvec_calloc((size_t)nthet * 2 * mT, sizeof(double));
  double *bz = gvec_malloc(sizeof(double) * (size_t)2 * nT * nzeta);
  tens_table_thet(f, dt, nthet, thet, bt);
  tens_table_zeta(f, dz, nzeta, zeta, bz);
  tens_core(f, nthet, nzeta, bt, bz, DOFs, y);
  free(bt); free(bz);
}

void gvec_fbase_tens_cache_init(const gvec_fbase *f, int nthet, int nzeta, const double *thet, const double *zeta,
                                gvec_fbase_tens_cache *c) {
  int mT = f->mTotal1D, nT = 2 * f->mn_max[1] + 1;
  c->nthet = nthet; c->nzeta = nzeta;
  for (int d = 0; d < 3; d++) {
    c->bt[d] = gvec_calloc((size_t)nthet * 2 * mT, sizeof(double));
    c->bz[d] = gvec_malloc(sizeof(double) * (size_t)2 * nT * (nzeta > 0 ? nzeta : 1));
    tens_table_thet(f, d, nthet, thet, c->bt[d]);
    tens_table_zeta(f, d, nzeta, zeta, c->bz[d]);
  }
}

void gvec_fbase_tens_cache_free(gvec_fbase_tens_cache *c) {
  for (int d = 0; d < 3; d++) { free(c->bt[d]); free(c->bz[d]); c->bt[d] = c->bz[d] = NULL; }
}

void gvec_fbase_evalDOF_xn_tens_cached(const gvec_fbase *f, const gvec_fbase_tens_cache *c, int deriv, const double *DOFs,
                                       double *y) {
  int dt, dz;
  tens_derivs(deriv, &dt, &dz);
  tens_core(f, c->nthet, c->nzeta, c->bt[dt], c->bz[dz], DOFs, y);
}

void gvec_fbase_evalDOF_IP(const gvec_fbase *f, int deriv, const double *DOFs, double *y_IP) {
  if (deriv != 0 && deriv != DERIV_THET && deriv != DERIV_ZETA) {
    gvec_fbase_evalDOF_xn(f, f->mn_IP, f->x_IP, deriv, DOFs, y_IP);
    return;
  }
  int mT = f->mTotal1D, nT = 2 * f->mn_max[1] + 1, nyq1 = f->mn_nyq[0], nyq2 = f->mn_nyq[1];
  double Amn_s[4096], Ct_s[8192];
  size_t na = (size_t)mT * nT, nc = (size_t)nyq1 * 2 * nT;
  double *Amn = na <= 4096 ? Amn_s : gvec_malloc(sizeof(double) * na);
  double *Ct = nc <= 8192 ? Ct_s : gvec_malloc(sizeof(double) * nc);
  dofs_to_Amn(f, DOFs, Amn);
  const double *bt = (deriv == DERIV_THET) ? f->base1D_dthet_IPthet : f->base1D_IPthet;
  const double *bz = (deriv == DERIV_ZETA) ? f->base1D_dzeta_IPzeta : f->base1D_IPzeta;
  dgemm_nn(2 * nyq1, mT, nT, bt, Amn, Ct);
  if (f->zf_h) zfold_eval(f, deriv == DERIV_ZETA, nyq1, Ct, y_IP); /* GVEC_FAST_ZETA */
  else dgemm_nn(nyq1, 2 * nT, nyq2, Ct, bz, y_IP);
  if (Amn != Amn_s) free(Amn);
  if (Ct != Ct_s) free(Ct);
}

void gvec_fbase_projectIPtoDOF(const gvec_fbase *f, int add, double factor, int deriv, const double *y_IP, double *DOFs) {
  if (deriv != 0 && deriv != DERIV_THET && deriv != DERIV_ZETA)
    GVEC_ABORT(NULL, "fbase_evalDOF_IP_tens: derivative must be 0,DERIV_THET,DERIV_ZETA!");
  int mT = f->mTotal1D, n_max = f->mn_max[1], nT = 2 * n_max + 1, nyq1 = f->mn_nyq[0], nyq2 = f->mn_nyq[1];
  double Amn_s[4096], Ct_s[8192];
  size_t na = (size_t)mT * nT, nc = (size_t)nyq1 * 2 * nT;
  double *Amn = na <= 4096 ? Amn_s : gvec_malloc(sizeof(double) * na);
  double *Ct = nc <= 8192 ? Ct_s : gvec_malloc(sizeof(double) * nc);
  const double *bt = (deriv == DERIV_THET) ? f->base1D_dthet_IPthet : f->base1D_IPthet;
  const double *bz = (deriv == DERIV_ZETA) ? f->base1D_dzeta_IPzeta : f->base1D_IPzeta;
  int n2 = 2 * nT, m2 = 2 * nyq1;
  /* __DGEMM_NT(Ctmp, nyq1,nyq2,y_IP, 2*nTotal,nyq2,base1D_zeta): DGEMM('N','T',nyq1,2*nT,nyq2,1,y,nyq1,bz,2*nT,0,C,nyq1) */
  if (f->zf_h) zfold_proj(f, deriv == DERIV_ZETA, nyq1, y_IP, Ct); /* GVEC_FAST_ZETA */
  else gvec_gemm_nt(nyq1, n2, nyq2, y_IP, nyq1, bz, n2, Ct, nyq1);
  /* __ADGEMM_TN(Amn,factor, 2*nyq1,mT,bt, 2*nyq1,nT,Ctmp): DGEMM('T','N',mT,nT,2*nyq1,factor,bt,2*nyq1,C,2*nyq1,0,Amn,mT) */
  gvec_gemm_tn(mT, nT, m2, factor, bt, m2, Ct, m2, Amn, mT);
  int off = mT - (f->mn_max[0] + 1);
#define AMN(r, n) Amn[((r) - 1) + (size_t)mT * ((n) + n_max)]
  for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) {
    double v = AMN(1 + XM(f, i), XN(f, i) / f->nfp);
    DOFs[i] = add ? DOFs[i] + v : v;
  }
  for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) {
    double v = AMN(off + 1 + XM(f, i), XN(f, i) / f->nfp);
    DOFs[i] = add ? DOFs[i] + v : v;
  }
#undef AMN
  if (Amn != Amn_s) free(Amn);
  if (Ct != Ct_s) free(Ct);
}

size_t gvec_fbase_project_batch_work(const gvec_fbase *f, int nb) {
  size_t nT = 2 * (size_t)f->mn_max[1] + 1, nyq1 = (size_t)f->mn_nyq[0];
  return (size_t)nb * (2 * nyq1 * 2 * nT + (size_t)f->mTotal1D * nT);
}

void gvec_fbase_projectIPtoDOF_batch(const gvec_fbase *f, int nb, int add, double factor, int deriv, const double *Y,
                                     double *DOFs, int ldd, double *work) {
  if (deriv != 0 && deriv != DERIV_THET && deriv != DERIV_ZETA)
    GVEC_ABORT(NULL, "fbase_evalDOF_IP_tens: derivative must be 0,DERIV_THET,DERIV_ZETA!");
  int mT = f->mTotal1D, n_max = f->mn_max[1], nT = 2 * n_max + 1, nyq1 = f->mn_nyq[0], nyq2 = f->mn_nyq[1];
  int n2 = 2 * nT, m2 = 2 * nyq1, mb = nyq1 * nb;
  size_t nc = (size_t)nyq1 * n2;
  double *Cs = work, *Ct = Cs + nc * nb, *Amn = Ct + nc * nb;
  const double *bt = (deriv == DERIV_THET) ? f->base1D_dthet_IPthet : f->base1D_IPthet;
  const double *bz = (deriv == DERIV_ZETA) ? f->base1D_dzeta_IPzeta : f->base1D_IPzeta;
  /* NT for all inputs at once: rows of Y are (i, b); element (i + nyq1*b, c) = Ctmp_b(i, c) of the single call */
  if (f->zf_h) zfold_proj(f, deriv == DERIV_ZETA, mb, Y, Cs); /* GVEC_FAST_ZETA */
  else gvec_gemm_nt(mb, n2, nyq2, Y, mb, bz, n2, Cs, mb);
  /* regroup to one contiguous Ctmp_b (nyq1, 2*nT) per input */
  for (int b = 0; b < nb; b++)
    for (int c = 0; c < n2; c++)
      memcpy(Ct + nc * b + (size_t)nyq1 * c, Cs + (size_t)nyq1 * b + (size_t)mb * c, sizeof(double) * (size_t)nyq1);
  /* TN for all inputs at once: column (n, b) of Amn is column n of Amn_b of the single call */
  gvec_gemm_tn(mT, nT * nb, m2, factor, bt, m2, Ct, m2, Amn, mT);
  int off = mT - (f->mn_max[0] + 1);
  for (int b = 0; b < nb; b++) {
    const double *Ab = Amn + (size_t)mT * nT * b;
    double *D = DOFs + (size_t)ldd * b;
#define AMN(r, n) Ab[((r) - 1) + (size_t)mT * ((n) + n_max)]
    for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) {
      double v = AMN(1 + XM(f, i), XN(f, i) / f->nfp);
      D[i] = add ? D[i] + v : v;
    }
    for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) {
      double v = AMN(off + 1 + XM(f, i), XN(f, i) / f->nfp);
      D[i] = add ? D[i] + v : v;
    }
#undef AMN
  }
}

void gvec_fbase_projectxntoDOF(const gvec_fbase *f, int add, double factor, int deriv, int np, const double *xn,
                               const double *yn, double *DOFs) {
  double *bx = gvec_malloc(sizeof(double) * (size_t)np * (size_t)f->modes);
  gvec_fbase_eval_xn(f, deriv, np, xn, bx);
  double radd = add ? 1.0 : 0.0;
  int inc = 1, modes = f->modes;
  dgemv_("T", &np, &modes, &factor, bx, &np, yn, &inc, &radd, DOFs, &inc, 1);
  free(bx);
}

void gvec_fbase_initDOF(const gvec_fbase *f, const double *g_IP, const double *tzs, double *DOFs) {
  if (!tzs) gvec_fbase_projectIPtoDOF(f, 0, f->d_thet * f->d_zeta, 0, g_IP, DOFs);
  else {
    double *xs = gvec_malloc(sizeof(double) * 2 * (size_t)f->mn_IP);
    for (int p = 0; p < f->mn_IP; p++) {
      xs[2 * p] = f->x_IP[2 * p] - f->x_IP[0] + tzs[0];
      xs[2 * p + 1] = f->x_IP[2 * p + 1] - f->x_IP[1] + tzs[1];
    }
    gvec_fbase_projectxntoDOF(f, 0, f->d_thet * f->d_zeta, 0, f->mn_IP, xs, g_IP, DOFs);
    free(xs);
  }
  for (int i = 0; i < f->modes; i++) DOFs[i] = f->snorm_base[i] * DOFs[i];
}

void gvec_fbase_change_base(const gvec_fbase *f, const gvec_fbase *old, int iterDim, int iterSize,
                            const double *old_data, double *sf_data) {
  int cond[5], mo = old->modes, ms = f->modes;
  if (gvec_fbase_same(f, old, cond)) { memcpy(sf_data, old_data, sizeof(double) * (size_t)mo * iterSize); return; }
  if (!cond[1]) GVEC_ABORT(NULL, "fBase_change_base: different nfp found, cannot change base!");
  if (!cond[3] && !(f->sin_cos == FB_SINCOS || old->sin_cos == FB_SINCOS))
    GVEC_ABORT(NULL, "fBase_change_base: cannot change base between sine and cosine!");
  int M = old->mn_max[0], Nn = old->mn_max[1], W = 2 * Nn + 1;
  int *mapS = gvec_malloc(sizeof(int) * (size_t)(M + 1) * W), *mapC = gvec_malloc(sizeof(int) * (size_t)(M + 1) * W);
  for (int i = 0; i < (M + 1) * W; i++) mapS[i] = mapC[i] = -1;
  for (int i = old->sin_range[0]; i < old->sin_range[1]; i++) mapS[XM(old, i) + (M + 1) * (XN(old, i) / old->nfp + Nn)] = i;
  for (int i = old->cos_range[0]; i < old->cos_range[1]; i++) mapC[XM(old, i) + (M + 1) * (XN(old, i) / old->nfp + Nn)] = i;
  memset(sf_data, 0, sizeof(double) * (size_t)ms * iterSize);
  for (int pass = 0; pass < 2; pass++) {
    int has = pass ? (old->cos_range[1] - old->cos_range[0] > 0) : (old->sin_range[1] - old->sin_range[0] > 0);
    if (!has) continue;
    int lo = pass ? f->cos_range[0] : f->sin_range[0], hi = pass ? f->cos_range[1] : f->sin_range[1];
    const int *map = pass ? mapC : mapS;
    for (int i = lo; i < hi; i++) {
      int m = XM(f, i), n = XN(f, i) / f->nfp;
      if (m > M || abs(n) > Nn) continue;
      int j = map[m + (M + 1) * (n + Nn)];
      if (j < 0) GVEC_ABORT(NULL, "fBase_change_base: mode (%d,%d) not in old base (undefined in Fortran)", m, n);
      for (int it = 0; it < iterSize; it++) {
        if (iterDim == 1) sf_data[it + (size_t)iterSize * i] = old_data[it + (size_t)iterSize * j];
        else sf_data[i + (size_t)ms * it] = old_data[j + (size_t)mo * it];
      }
    }
  }
  free(mapS); free(mapC);
}

/* ================================================================ tensor-product base */
void gvec_base_init(gvec_base *b, int deg, int continuity, const gvec_sgrid *grid, int degGP, const int mn_max[2],
                    const int mn_nyq[2], int nfp, const char *sin_cos, int exclude_mn_zero) {
  gvec_sbase_init(&b->s, deg, continuity, grid, degGP);
  gvec_fbase_init(&b->f, mn_max, mn_nyq, nfp, sin_cos, exclude_mn_zero);
}

void gvec_base_free(gvec_base *b) { gvec_sbase_free(&b->s); gvec_fbase_free(&b->f); }

static void eval_s(const gvec_base *b, const double *Bt, const double *DOFs, double *y_tmp);
void gvec_base_eval_s(const gvec_base *b, int deriv_s, const double *DOFs, double *y_tmp) {
  eval_s(b, deriv_s == DERIV_S ? b->s.base_ds_GP : b->s.base_GP, DOFs, y_tmp);
}

/* y_tmp(nGP, modes) = radial evaluation per mode (MATMUL per element) */
static void eval_s(const gvec_base *b, const double *Bt, const double *DOFs, double *y_tmp) {
  const gvec_sbase *s = &b->s;
  int nB = s->nBase, nGP = s->nGP, deg = s->deg, dGP = s->degGP, modes = b->f.modes;
  /* gfortran inlines this MATMUL (base.F90) as: y=0; DO k; DO g: y(g)=y(g)+A(g,k)*x(k) */
  for (int im = 0; im < modes; im++)
    for (int e = 1; e <= s->grid->nElems; e++) {
      int j = s->base_offset[e - 1], i0 = (e - 1) * (dGP + 1);
      double *y = y_tmp + i0 + (size_t)nGP * im;
      const double *x = DOFs + (j - 1) + (size_t)nB * im;
      for (int g = 0; g <= dGP; g++) y[g] = 0.0;
      for (int k = 0; k <= deg; k++) {
        const double *a = &SB_GP(s, Bt, 0, k, e);
        double xk = x[k];
        for (int g = 0; g <= dGP; g++) y[g] = y[g] + a[g] * xk;
      }
    }
}

/* ------------------------------------------------------------------------------------------------ GPU (gvec_gpu.h) */
/* position of every mode in Amn(mT, nT), 0-based, exactly as dofs_to_Amn / the AMN gather of projectIPtoDOF */
__attribute__((unused)) static void gpu_desc(const gvec_fbase *f, gvec_gpu_fb *d, int *idx) {
  int mT = f->mTotal1D, n_max = f->mn_max[1], off = mT - (f->mn_max[0] + 1);
  for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) idx[i] = XM(f, i) + mT * (XN(f, i) / f->nfp + n_max);
  for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) idx[i] = off + XM(f, i) + mT * (XN(f, i) / f->nfp + n_max);
  d->key = f;
  d->nyq1 = f->mn_nyq[0]; d->nyq2 = f->mn_nyq[1];
  d->mT = mT; d->nT = 2 * n_max + 1; d->modes = f->modes;
  d->bt[0] = f->base1D_IPthet; d->bt[1] = f->base1D_dthet_IPthet;
  d->bz[0] = f->base1D_IPzeta; d->bz[1] = f->base1D_dzeta_IPzeta;
  d->amn_idx = idx;
}

int gvec_fbase_gpu_ok(const gvec_fbase *f) { return gvec_gpu_enabled() && !f->zf_h; }

void gvec_fbase_gpu_desc(const gvec_fbase *f, gvec_gpu_fb *d, int *idx) { gpu_desc(f, d, idx); }

__attribute__((unused)) static int gpu_dsel(int deriv) { return deriv == DERIV_THET ? GVEC_GPU_DTHET : (deriv == DERIV_ZETA ? GVEC_GPU_DZETA : GVEC_GPU_VAL); }

void gvec_fbase_project_GP_gpu(const gvec_fbase *f, int nGP, int nterm, const int *derivs, const double *const *ins,
                               const double *factors, double *F_GP) {
#ifdef GVEC_CUDA
  gvec_gpu_fb d;
  int *idx = gvec_malloc(sizeof(int) * (size_t)(f->modes > 0 ? f->modes : 1)), ds[8];
  if (nterm > 8) GVEC_ABORT(NULL, "gvec_fbase_project_GP_gpu: at most 8 terms");
  for (int t = 0; t < nterm; t++) ds[t] = gpu_dsel(derivs[t]);
  gpu_desc(f, &d, idx);
  gvec_gpu_project_IP(&d, nGP, nterm, ds, ins, factors, F_GP);
  free(idx);
#else
  (void)f; (void)nGP; (void)nterm; (void)derivs; (void)ins; (void)factors; (void)F_GP;
  GVEC_ABORT(NULL, "gvec_fbase_project_GP_gpu called in a build without GPU support");
#endif
}

#ifdef GVEC_CUDA
/* the per-g evalDOF_IP loops of gvec_base_evalDOF(_all) on the GPU: nd outputs (mn_IP, nGP) from y_tmp(nGP, modes) */
static void gpu_eval_all(const gvec_fbase *f, int nGP, const double *y_tmp, int nd, const int *derivs, double *const *outs) {
  gvec_gpu_fb d;
  int *idx = gvec_malloc(sizeof(int) * (size_t)(f->modes > 0 ? f->modes : 1)), ds[3];
  for (int k = 0; k < nd; k++) ds[k] = gpu_dsel(derivs[k]);
  gpu_desc(f, &d, idx);
  gvec_gpu_eval_IP(&d, nGP, y_tmp, nd, ds, outs);
  free(idx);
}
#endif

void gvec_base_evalDOF(const gvec_base *b, const int deriv[2], const double *DOFs, double *y_IP_GP) {
  const gvec_sbase *s = &b->s;
  int nGP = s->nGP, modes = b->f.modes, mn_IP = b->f.mn_IP;
  double *y_tmp = gvec_malloc(sizeof(double) * (size_t)nGP * modes), *row = gvec_malloc(sizeof(double) * (size_t)modes);
  if (deriv[0] == 0) eval_s(b, s->base_GP, DOFs, y_tmp);
  else if (deriv[0] == DERIV_S) eval_s(b, s->base_ds_GP, DOFs, y_tmp);
  else GVEC_ABORT(NULL, "base_evalDOF: deriv(1) must be 0 or DERIV_S");
#ifdef GVEC_CUDA
  if ((deriv[1] == 0 || deriv[1] == DERIV_THET || deriv[1] == DERIV_ZETA) && gvec_fbase_gpu_ok(&b->f)) {
    gpu_eval_all(&b->f, nGP, y_tmp, 1, &deriv[1], &y_IP_GP);
    free(y_tmp); free(row);
    return;
  }
#endif
  for (int g = 0; g < nGP; g++) {
    for (int im = 0; im < modes; im++) row[im] = y_tmp[g + (size_t)nGP * im];
    gvec_fbase_evalDOF_IP(&b->f, deriv[1], row, y_IP_GP + (size_t)mn_IP * g);
  }
  free(y_tmp); free(row);
}

void gvec_base_evalDOF_all(const gvec_base *b, const double *DOFs, double *y, double *dyt, double *dyz) {
  const gvec_sbase *s = &b->s;
  int nGP = s->nGP, modes = b->f.modes, mn_IP = b->f.mn_IP;
  double *y_tmp = gvec_malloc(sizeof(double) * (size_t)nGP * modes), *row = gvec_malloc(sizeof(double) * (size_t)modes);
  eval_s(b, s->base_GP, DOFs, y_tmp);
#ifdef GVEC_CUDA
  if (gvec_fbase_gpu_ok(&b->f)) {
    int dv[3], nd = 0;
    double *outs[3];
    if (y) { dv[nd] = 0; outs[nd++] = y; }
    if (dyt) { dv[nd] = DERIV_THET; outs[nd++] = dyt; }
    if (dyz) { dv[nd] = DERIV_ZETA; outs[nd++] = dyz; }
    if (nd) gpu_eval_all(&b->f, nGP, y_tmp, nd, dv, outs);
    free(y_tmp); free(row);
    return;
  }
#endif
  for (int g = 0; g < nGP; g++) {
    for (int im = 0; im < modes; im++) row[im] = y_tmp[g + (size_t)nGP * im];
    if (y) gvec_fbase_evalDOF_IP(&b->f, 0, row, y + (size_t)mn_IP * g);
    if (dyt) gvec_fbase_evalDOF_IP(&b->f, DERIV_THET, row, dyt + (size_t)mn_IP * g);
    if (dyz) gvec_fbase_evalDOF_IP(&b->f, DERIV_ZETA, row, dyz + (size_t)mn_IP * g);
  }
  free(y_tmp); free(row);
}

double gvec_base_evalDOF_x(const gvec_base *b, const double x[3], const int deriv[2], const double *DOFs) {
  int modes = b->f.modes, nB = b->s.nBase;
  double *yt = gvec_malloc(sizeof(double) * (size_t)modes);
  for (int im = 0; im < modes; im++) yt[im] = gvec_sbase_evalDOF_s(&b->s, x[0], deriv[0], DOFs + (size_t)nB * im);
  double y = gvec_fbase_evalDOF_x(&b->f, x + 1, deriv[1], yt);
  free(yt);
  return y;
}

void gvec_base_change_base(const gvec_base *b, const gvec_base *old, const double *old_data, double *sf_data) {
  int nBo = old->s.nBase;
  double *tmp = gvec_malloc(sizeof(double) * (size_t)nBo * b->f.modes);
  gvec_fbase_change_base(&b->f, &old->f, 1, nBo, old_data, tmp);
  gvec_sbase_change_base(&b->s, &old->s, 2, b->f.modes, tmp, sf_data);
  free(tmp);
}
