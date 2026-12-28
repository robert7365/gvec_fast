#ifndef GVEC_GPU_H
#define GVEC_GPU_H
/* GPU (CUDA) path of the GVEC C port, development stage (docs/HISTORY.md, section "GPU path").
 *
 * Build option GVEC_CUDA (CMake, default OFF) compiles src/gvec_gpu.cu; the run-time switch is the environment
 * variable GVEC_GPU=1. Without the switch, or in a build without CUDA, every computation runs on the CPU exactly as
 * before. Requesting GVEC_GPU=1 in a build without CUDA, or without a usable GPU, stops with an error (no silent
 * fall-back: the user asked for the GPU).
 *
 * Step 1: the Fourier transforms on the integration grid (fbase evalDOF_IP for all radial Gauss points of a base,
 * and the chains of projectIPtoDOF calls of eval_force). The kernels keep the summation order of gemm.c (one thread
 * per output element, sum over the inner index in order, multiply and add rounded separately), so the results are
 * bit-identical to the CPU path with GVEC_FAST_GEMM=OFF. GVEC_FAST_ZETA is not supported on the GPU path (the CPU
 * code is used for bases with the folded transform).
 *
 * This header is plain C and is also included from the CUDA file (C++). */
#ifdef __cplusplus
extern "C" {
#endif

/* Plain description of one Fourier basis for the GPU module (no pointers into project structs are kept). */
typedef struct {
  const void *key;           /* identity of the basis: the address of its gvec_fbase */
  int nyq1, nyq2;            /* integration points in theta, zeta (mn_IP = nyq1*nyq2) */
  int mT, nT;                /* mTotal1D, 2*n_max+1 */
  int modes;
  const double *bt[2];       /* base1D_IPthet, base1D_dthet_IPthet: (2*nyq1, mT) */
  const double *bz[2];       /* base1D_IPzeta, base1D_dzeta_IPzeta: (2*nT, nyq2) */
  const int *amn_idx;        /* (modes): position of mode im in Amn(mT, nT), 0-based */
} gvec_gpu_fb;

/* derivative selector of the GPU calls: 0 value, 1 d/dtheta, 2 d/dzeta */
enum { GVEC_GPU_VAL = 0, GVEC_GPU_DTHET = 1, GVEC_GPU_DZETA = 2 };

#ifdef GVEC_CUDA
/* 1 if GVEC_GPU is set (not empty, not "0") and a CUDA device is usable; aborts if GVEC_GPU is set but no device is
 * usable; 0 if GVEC_GPU is not set. Checked once per process. */
int gvec_gpu_enabled(void);
/* drop the device copy of a basis (called when the basis is freed) */
void gvec_gpu_forget(const void *key);
/* outs[k] (mn_IP, nGP) = derivative dsel[k] of the Fourier series with coefficients y_tmp(nGP, modes) row g, for all
 * Gauss points g (the per-g evalDOF_IP of the CPU path) */
void gvec_gpu_eval_IP(const gvec_gpu_fb *fb, int nGP, const double *y_tmp, int nd, const int *dsel, double *const *outs);
/* F_GP(nGP, modes): for each g, F_GP(g,:) = sum over t of projectIPtoDOF(factor = factors[t*nGP+g], deriv dsel[t],
 * ins[t](:, g)), the terms added in the order t = 0, 1, ... (the add=0, add=1, ... chain of the CPU path) */
void gvec_gpu_project_IP(const gvec_gpu_fb *fb, int nGP, int nterm, const int *dsel, const double *const *ins,
                         const double *factors, double *F_GP);
#endif

/* ---- Step 2: device-resident grid evaluation (eval_aux, eval_energy, build_precond grid sums, eval_force).
 * The grid arrays stay on the device; only radial coefficients y_tmp go up and small results come back.
 * Results differ from the CPU path at rounding level (other FMA use, tree reductions); the transforms themselves are
 * the bit-identical kernels of step 1. Map 21 (axisNB) only. */
typedef struct {
  const void *key;           /* identity: the address of the gvec_mhd3d */
  int nGP, mn_IP, nyq1, nyq2;
  const double *frame;       /* (25, nyq2): T, Np, Bp, N, B, NxB (3 each), NN, NB, BB, NpN, NpB, BpN, BpB per zeta */
  const double *w_GP, *pres_GP, *chiPrime_GP, *phiPrime_GP, *phiPrime2_GP; /* (nGP) */
  double mu_0, dthet_dzeta;
} gvec_gpu_grid;

/* grid arrays (mn_IP, nGP) in the order of gvec_gpu_grid_to_host */
enum {
  GA_X1, GA_X2, GA_dX1_ds, GA_dX2_ds, GA_dX1_dthet, GA_dX2_dthet, GA_dX1_dzeta, GA_dX2_dzeta, GA_dLA_dthet, GA_dLA_dzeta,
  GA_J_h, GA_g_tt, GA_g_tz, GA_g_zz, GA_Jh_dq1, GA_gtt_dq1, GA_gtz_dq1, GA_gzz_dq1, GA_Jh_dq2, GA_gtt_dq2, GA_gtz_dq2,
  GA_gzz_dq2, GA_g_t1, GA_g_t2, GA_g_z1, GA_g_z2, GA_Gh11, GA_Gh22, GA_J_p, GA_detJ, GA_b_thet, GA_b_zeta, GA_sJ_p,
  GA_sJ_h, GA_sdetJ, GA_sJ_bcov_thet, GA_sJ_bcov_zeta, GA_bbcov_sJ, GA_N
};

#ifdef GVEC_CUDA
/* eval_aux part 1: X1, X2 and their derivatives (from y_tmp of value and d/ds, (nGP, modes)), map, J_p, detJ;
 * returns min and max of detJ */
void gvec_gpu_aux_A(const gvec_gpu_grid *G, const gvec_gpu_fb *f1, const gvec_gpu_fb *f2, const double *y1,
                    const double *y1s, const double *y2, const double *y2s, double minmax[2]);
/* eval_aux part 2 (after a good Jacobian): LA derivatives, b, sJ, bcov, bbcov */
void gvec_gpu_aux_B(const gvec_gpu_grid *G, const gvec_gpu_fb *fL, const double *yL);
/* per Gauss point: Wmag_GP = sum over points of bbcov_sJ, Vprime_GP = sum of detJ */
void gvec_gpu_energy(const gvec_gpu_grid *G, double *Wmag_GP, double *Vprime_GP);
/* build_precond grid sums: D(nGP, 13) as m->D_buf */
void gvec_gpu_precond_D(const gvec_gpu_grid *G, double *D);
/* eval_force up to the Fourier projection: F1/F1s (nGP, modes X1), F2/F2s (X2), FL (LA), as FGP/FdsGP of the CPU path */
void gvec_gpu_force(const gvec_gpu_grid *G, const gvec_gpu_fb *f1, const gvec_gpu_fb *f2, const gvec_gpu_fb *fL,
                    double *F1, double *F1s, double *F2, double *F2s, double *FL);
/* copy all GA_N grid arrays to the host (host[k] has mn_IP*nGP doubles) */
void gvec_gpu_grid_to_host(const gvec_gpu_grid *G, double *const *host);
void gvec_gpu_grid_forget(const void *key);
#else
#include <stdlib.h>
#include <string.h>
#include "gvec_util.h"
static inline int gvec_gpu_enabled(void) {
  const char *s = getenv("GVEC_GPU");
  if (s && *s && strcmp(s, "0") != 0)
    GVEC_ABORT("NotImplementedError", "GVEC_GPU=%s was requested, but this build has no GPU support (configure with -DGVEC_CUDA=ON)", s);
  return 0;
}
static inline void gvec_gpu_forget(const void *key) { (void)key; }
static inline void gvec_gpu_grid_forget(const void *key) { (void)key; }
#endif

#ifdef __cplusplus
}
#endif
#endif
