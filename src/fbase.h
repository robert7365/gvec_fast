#ifndef GVEC_FBASE_H
#define GVEC_FBASE_H
/* Fourier basis in (theta,zeta) (MODgvec_fBase, src/base/fbase.F90) and tensor-product basis (MODgvec_base,
 * src/base/base.F90), GVEC v1.5.1. Arrays are Fortran column-major; mode indices in the API are 0-based
 * (Fortran iMode-1). The bound procedures used by GVEC are the tensor-product ones:
 * evalDOF_IP -> fBase_evalDOF_IP_tens, projectIPtoDOF -> fBase_projectIPtoDOF_tens. */
#include "gvec_gpu.h"
#include "sbase.h"
#include <stddef.h>

enum { FB_SIN = 1, FB_COS = 2, FB_SINCOS = 3 };
enum { MN_ZERO = 0, M_ODD = 1, M_EVEN = 2, M_ZERO = 3, M_ODD_FIRST = 4 };
enum { DERIV_THET = 2, DERIV_ZETA = 3, DERIV_THET_THET = 22, DERIV_THET_ZETA = 23, DERIV_ZETA_ZETA = 33 };

typedef struct {
  int mn_max[2], mn_nyq[2], mn_IP, nfp, sin_cos, exclude_mn_zero;
  int modes, sin_range[2], cos_range[2], mn_zero_mode, mTotal1D;
  double d_thet, d_zeta;
  int *Xmn;            /* (2, modes): m, n*nfp */
  int *zero_odd_even;  /* (modes) */
  double *snorm_base;  /* (modes) */
  double *x_IP;        /* (2, mn_IP), theta fastest */
  double *thet_IP, *zeta_IP;                      /* (m_nyq), (n_nyq) */
  double *base_IP, *base_dthet_IP, *base_dzeta_IP; /* (mn_IP, modes) */
  double *base1D_IPthet, *base1D_dthet_IPthet;    /* (m_nyq, 2, mTotal1D) */
  double *base1D_IPzeta, *base1D_dzeta_IPzeta;    /* (2, -n_max:n_max, n_nyq) */
  void *shared; /* NULL: arrays owned by this struct; else the cache entry of gvec_fbase_init_cached (read-only) */
  /* Folded zeta transform (run-time switch GVEC_FAST_ZETA=1, read at init; off by default): zf_h = 0 when off, else
   * ceil(n_nyq/2). zf_F[k][d]: half-point basis rows of base1D_IPzeta (k=0) or base1D_dzeta_IPzeta (k=1), d=0: cos
   * type (n = 0..n_max, (n_max+1, zf_h)), d=1: sin type (n = 1..n_max, (n_max, zf_h)); zf_p[k][d]: parity (+1/-1)
   * of that row under zeta -> 2pi/nfp - zeta. Not bit-identical to the Fortran (sums regrouped), rounding level. */
  int zf_h, zf_p[2][2];
  double *zf_F[2][2];
} gvec_fbase;

/* 1 if GVEC_FAST_ZETA is set to a value other than "0" or empty (read on every call) */
int gvec_fbase_fast_zeta_requested(void);

/* sin_cos given as the Fortran string ("_sin_", "_cos_", "_sincos_", substring test as in Fortran) */
void gvec_fbase_init(gvec_fbase *f, const int mn_max[2], const int mn_nyq[2], int nfp, const char *sin_cos,
                     int exclude_mn_zero);
/* Same result as gvec_fbase_init (bit for bit: the arrays are a pure function of the arguments), but the arrays are
 * shared with other bases initialised with the same arguments and are read-only. Kept after the last user is freed,
 * up to GVEC_FBASE_CACHE_MB megabytes of unused entries (default 512, 0 disables keeping). Free with gvec_fbase_free. */
void gvec_fbase_init_cached(gvec_fbase *f, const int mn_max[2], const int mn_nyq[2], int nfp, const char *sin_cos,
                            int exclude_mn_zero);
void gvec_fbase_free(gvec_fbase *f);
/* Batched gvec_fbase_projectIPtoDOF (add, factor, deriv as there) for nb inputs. Y holds the nb inputs y_IP_b
 * (nyq1, nyq2) stacked by rows: element (i, l) of input b is Y[i + nyq1*b + nyq1*nb*l]. Output b goes to
 * DOFs + ldd*b. Every output equals the single call on y_IP_b bit for bit (same summation order per element).
 * work: gvec_fbase_project_batch_work(f, nb) doubles. */
size_t gvec_fbase_project_batch_work(const gvec_fbase *f, int nb);
void gvec_fbase_projectIPtoDOF_batch(const gvec_fbase *f, int nb, int add, double factor, int deriv, const double *Y,
                                     double *DOFs, int ldd, double *work);
/* GPU path (gvec_gpu.h): 1 if GVEC_GPU is active and the basis can use it (not with GVEC_FAST_ZETA). Aborts if
 * GVEC_GPU is requested in a build without CUDA. */
int gvec_fbase_gpu_ok(const gvec_fbase *f);
/* F_GP(nGP, modes): for each Gauss point g the chain of projectIPtoDOF calls of eval_force,
 * F_GP(g,:) = proj(factors[0*nGP+g], derivs[0], ins[0](:,g)), then += proj(factors[1*nGP+g], derivs[1], ins[1](:,g)), ...;
 * ins[t] are (mn_IP, nGP) arrays; derivs 0, DERIV_THET or DERIV_ZETA. Only when gvec_fbase_gpu_ok(f). */
void gvec_fbase_project_GP_gpu(const gvec_fbase *f, int nGP, int nterm, const int *derivs, const double *const *ins,
                               const double *factors, double *F_GP);
int gvec_fbase_same(const gvec_fbase *a, const gvec_fbase *b, int cond[5]);
/* base_xn (np, modes) = basis (or derivative) at points xn(2,np) */
void gvec_fbase_eval_xn(const gvec_fbase *f, int deriv, int np, const double *xn, double *base_xn);
double gvec_fbase_evalDOF_x(const gvec_fbase *f, const double x[2], int deriv, const double *DOFs);
void gvec_fbase_evalDOF_xn(const gvec_fbase *f, int np, const double *xn, int deriv, const double *DOFs, double *y);
void gvec_fbase_evalDOF_xn_tens(const gvec_fbase *f, int nthet, int nzeta, const double *thet, const double *zeta,
                                int deriv, const double *DOFs, double *y);
/* the 1D tables of evalDOF_xn_tens for derivative orders 0, 1, 2 in theta and zeta, built once for repeated
 * evaluations on the same (theta, zeta) lists; results equal gvec_fbase_evalDOF_xn_tens bit for bit */
typedef struct {
  int nthet, nzeta;
  double *bt[3], *bz[3];
} gvec_fbase_tens_cache;
void gvec_fbase_tens_cache_init(const gvec_fbase *f, int nthet, int nzeta, const double *thet, const double *zeta,
                                gvec_fbase_tens_cache *c);
void gvec_fbase_tens_cache_free(gvec_fbase_tens_cache *c);
void gvec_fbase_evalDOF_xn_tens_cached(const gvec_fbase *f, const gvec_fbase_tens_cache *c, int deriv, const double *DOFs,
                                       double *y);
void gvec_fbase_evalDOF_IP(const gvec_fbase *f, int deriv, const double *DOFs, double *y_IP); /* tensor version */
void gvec_fbase_projectIPtoDOF(const gvec_fbase *f, int add, double factor, int deriv, const double *y_IP,
                               double *DOFs); /* tensor version */
void gvec_fbase_projectxntoDOF(const gvec_fbase *f, int add, double factor, int deriv, int np, const double *xn,
                               const double *yn, double *DOFs);
/* thet_zeta_start NULL: standard projection */
void gvec_fbase_initDOF(const gvec_fbase *f, const double *g_IP, const double *thet_zeta_start, double *DOFs);
/* iterDim = 1: data (iterSize, modes); iterDim = 2: data (modes, iterSize) */
void gvec_fbase_change_base(const gvec_fbase *f, const gvec_fbase *old, int iterDim, int iterSize,
                            const double *old_data, double *sf_data);

/* tensor-product basis */
typedef struct {
  gvec_sbase s;
  gvec_fbase f;
} gvec_base;

void gvec_base_init(gvec_base *b, int deg, int continuity, const gvec_sgrid *grid, int degGP, const int mn_max[2],
                    const int mn_nyq[2], int nfp, const char *sin_cos, int exclude_mn_zero);
void gvec_base_free(gvec_base *b);
/* DOFs (nBase, modes); y_IP_GP (mn_IP, nGP). deriv[0]: 0 or DERIV_S; deriv[1]: 0, DERIV_THET, DERIV_ZETA (others via evalDOF_xn) */
void gvec_base_evalDOF(const gvec_base *b, const int deriv[2], const double *DOFs, double *y_IP_GP);
void gvec_base_evalDOF_all(const gvec_base *b, const double *DOFs, double *y, double *dy_dthet, double *dy_dzeta);
/* radial stage of evalDOF: y_tmp(nGP, modes) at the Gauss points; deriv_s 0 or DERIV_S */
void gvec_base_eval_s(const gvec_base *b, int deriv_s, const double *DOFs, double *y_tmp);
/* GPU descriptor of the Fourier basis (gvec_gpu.h); idx must hold f->modes ints and live as long as d is used */
void gvec_fbase_gpu_desc(const gvec_fbase *f, gvec_gpu_fb *d, int *idx);
double gvec_base_evalDOF_x(const gvec_base *b, const double x[3], const int deriv[2], const double *DOFs);
/* old_data (old nBase, old modes) -> sf_data (nBase, modes) */
void gvec_base_change_base(const gvec_base *b, const gvec_base *old, const double *old_data, double *sf_data);

#endif
