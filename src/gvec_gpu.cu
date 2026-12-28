// GPU (CUDA) path of the GVEC C port, step 1: Fourier transforms on the integration grid. See gvec_gpu.h.
//
// Bit-identity with the CPU path (gemm.c, GVEC_FAST_GEMM=OFF): every output element is computed by one thread as
// s = 0; for l in order: s = s + (B(l,j)*A(i,l)) with the product and the sum rounded separately (__dmul_rn,
// __dadd_rn are never contracted to an FMA); gemm_tn's alpha*s is __dmul_rn(alpha, s). The scatter of the
// coefficients into Amn, the gather back into modes and the add chains copy or add exactly as fbase.c does.
// Checked with tests/run_e2e_test.sh under GVEC_GPU=1 (docs/HISTORY.md, section "GPU path").
#include <cuda_runtime.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <vector>

#include "gvec_gpu.h"

extern "C" void gvec_abort_at(const char *file, int line, const char *typeinfo, const long *intinfo,
                              const double *realinfo, const char *fmt, ...);

#define CK(x)                                                                                                     \
  do {                                                                                                            \
    cudaError_t e_ = (x);                                                                                         \
    if (e_ != cudaSuccess)                                                                                        \
      gvec_abort_at(__FILE__, __LINE__, "RuntimeError", NULL, NULL, "CUDA error in %s: %s", #x, cudaGetErrorString(e_)); \
  } while (0)

// ------------------------------------------------------------------------------------------------ kernels
// batched C_b(m x n) = A_b(m x k) * B_b(k x n); A_b = A + b*sA (column-major, lda); B_b(l, j) = B[b*sB + l*sbl + j*sbj]
__global__ void k_gemm_nn(int m, int n, int k, const double *__restrict__ A, int lda, long sA, const double *__restrict__ B,
                          int sbl, int sbj, long sB, double *__restrict__ C, int ldc, long sC) {
  int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y, b = blockIdx.z;
  if (i >= m) return;
  const double *Ab = A + (size_t)b * sA, *Bb = B + (size_t)b * sB;
  double s = 0.0;
  for (int l = 0; l < k; l++) s = __dadd_rn(s, __dmul_rn(Bb[(size_t)l * sbl + (size_t)j * sbj], Ab[i + (size_t)lda * l]));
  C[(size_t)b * sC + i + (size_t)ldc * j] = s;
}
// batched C_b(m x n) = alpha[b] * (A(k x m)^T * B_b(k x n)), A shared, B_b = B + b*sB
__global__ void k_gemm_tn(int m, int n, int k, const double *__restrict__ A, int lda, const double *__restrict__ B, int ldb,
                          long sB, const double *__restrict__ alpha, double *__restrict__ C, int ldc, long sC) {
  int i = blockIdx.x * blockDim.x + threadIdx.x, j = blockIdx.y, b = blockIdx.z;
  if (i >= m) return;
  const double *Bb = B + (size_t)b * sB;
  double s = 0.0;
  for (int l = 0; l < k; l++) s = __dadd_rn(s, __dmul_rn(A[l + (size_t)lda * i], Bb[l + (size_t)ldb * j]));
  C[(size_t)b * sC + i + (size_t)ldc * j] = __dmul_rn(alpha[b], s);
}
// Amn_g[idx[im]] = y_tmp[g + nGP*im] (Amn zeroed before)
__global__ void k_scatter(int nGP, int modes, int nA, const int *__restrict__ idx, const double *__restrict__ y_tmp,
                          double *__restrict__ Amn) {
  int im = blockIdx.x * blockDim.x + threadIdx.x, g = blockIdx.y;
  if (im < modes) Amn[(size_t)g * nA + idx[im]] = y_tmp[g + (size_t)nGP * im];
}
// F[g + nGP*im] = (first ? v : F + v), v = Amn_g[idx[im]]
__global__ void k_gather(int nGP, int modes, int nA, const int *__restrict__ idx, const double *__restrict__ Amn, int first,
                         double *__restrict__ F) {
  int im = blockIdx.x * blockDim.x + threadIdx.x, g = blockIdx.y;
  if (im >= modes) return;
  double v = Amn[(size_t)g * nA + idx[im]];
  size_t o = g + (size_t)nGP * im;
  F[o] = first ? v : __dadd_rn(F[o], v);
}

// ------------------------------------------------------------------------------------------------ state
namespace {
struct DevFB {
  const void *key;
  int nyq1, nyq2, mT, nT, modes;
  double *bt[2], *bz[2];
  int *idx;
};
std::deque<DevFB> g_fb;  // deque: adding a basis does not move the others (references to them stay valid)
int g_state = -1;  // -1 unknown, 0 off, 1 on

struct Buf {  // grow-only device buffer
  void *p = nullptr;
  size_t n = 0;
  void *get(size_t bytes) {
    if (bytes > n) {
      if (p) CK(cudaFree(p));
      CK(cudaMalloc(&p, bytes));
      n = bytes;
    }
    return p;
  }
};
Buf b_ytmp, b_amn, b_ct, b_y, b_f, b_fac;

template <class T> T *upload(const T *h, size_t n) {
  T *d;
  CK(cudaMalloc(&d, n * sizeof(T)));
  CK(cudaMemcpy(d, h, n * sizeof(T), cudaMemcpyHostToDevice));
  return d;
}

const DevFB &device_basis(const gvec_gpu_fb *fb) {
  for (auto &d : g_fb)
    if (d.key == fb->key && d.nyq1 == fb->nyq1 && d.nyq2 == fb->nyq2 && d.mT == fb->mT && d.nT == fb->nT && d.modes == fb->modes)
      return d;
  DevFB d;
  d.key = fb->key; d.nyq1 = fb->nyq1; d.nyq2 = fb->nyq2; d.mT = fb->mT; d.nT = fb->nT; d.modes = fb->modes;
  for (int v = 0; v < 2; v++) {
    d.bt[v] = upload(fb->bt[v], (size_t)2 * fb->nyq1 * fb->mT);
    d.bz[v] = upload(fb->bz[v], (size_t)2 * fb->nT * fb->nyq2);
  }
  d.idx = upload(fb->amn_idx, (size_t)fb->modes);
  g_fb.push_back(d);
  return g_fb.back();
}
inline int bt_of(int dsel) { return dsel == GVEC_GPU_DTHET ? 1 : 0; }
inline int bz_of(int dsel) { return dsel == GVEC_GPU_DZETA ? 1 : 0; }
inline unsigned blocks(int n, int t) { return (unsigned)((n + t - 1) / t); }
}  // namespace

extern "C" int gvec_gpu_enabled(void) {
  if (g_state >= 0) return g_state;
  const char *s = getenv("GVEC_GPU");
  if (!(s && *s && strcmp(s, "0") != 0)) return g_state = 0;
  int n = 0;
  cudaError_t e = cudaGetDeviceCount(&n);
  if (e != cudaSuccess || n < 1)
    gvec_abort_at(__FILE__, __LINE__, "RuntimeError", NULL, NULL, "GVEC_GPU=%s was requested, but no CUDA device is usable: %s", s,
                  e != cudaSuccess ? cudaGetErrorString(e) : "no device");
  CK(cudaSetDevice(0));
  return g_state = 1;
}

extern "C" void gvec_gpu_forget(const void *key) {
  for (size_t i = 0; i < g_fb.size(); i++)
    if (g_fb[i].key == key) {
      for (int v = 0; v < 2; v++) { cudaFree(g_fb[i].bt[v]); cudaFree(g_fb[i].bz[v]); }
      cudaFree(g_fb[i].idx);
      g_fb.erase(g_fb.begin() + (long)i);
      i--;
    }
}

// ---- device-to-device cores of the transforms (bit-identical to gemm.c, see the header of this file)
// scatter the radial coefficients d_ytmp (nGP, modes) into Amn (all g) in b_amn
static double *scatter_amn(const DevFB &d, int nGP, const double *d_ytmp) {
  int nA = d.mT * d.nT;
  double *amn = (double *)b_amn.get(sizeof(double) * (size_t)nGP * nA);
  CK(cudaMemsetAsync(amn, 0, sizeof(double) * (size_t)nGP * nA));
  k_scatter<<<dim3(blocks(d.modes, 128), nGP), 128>>>(nGP, d.modes, nA, d.idx, d_ytmp, amn);
  return amn;
}
// d_out (mn_IP, nGP) = derivative dsel of the series with coefficients amn (from scatter_amn)
static void eval_dev(const DevFB &d, int nGP, const double *amn, int dsel, double *d_out) {
  int nyq1 = d.nyq1, nyq2 = d.nyq2, mT = d.mT, nT = d.nT, n2 = 2 * nT, m2 = 2 * nyq1, nA = mT * nT;
  size_t mn = (size_t)nyq1 * nyq2, nct = (size_t)m2 * nT;
  double *ct = (double *)b_ct.get(sizeof(double) * (size_t)nGP * nct);
  // theta stage: Ct_g(2nyq1 x nT) = bt(2nyq1 x mT) * Amn_g(mT x nT)          (fbase.c dgemm_nn(2*nyq1, mT, nT))
  k_gemm_nn<<<dim3(blocks(m2, 128), nT, nGP), 128>>>(m2, nT, mT, d.bt[bt_of(dsel)], m2, 0, amn, 1, mT, nA, ct, m2, (long)nct);
  // zeta stage: y_g(nyq1 x nyq2) = Ct_g(nyq1 x 2nT) * bz(2nT x nyq2)           (fbase.c dgemm_nn(nyq1, 2*nT, nyq2))
  k_gemm_nn<<<dim3(blocks(nyq1, 128), nyq2, nGP), 128>>>(nyq1, nyq2, n2, ct, nyq1, (long)nct, d.bz[bz_of(dsel)], 1, n2, 0, d_out,
                                                         nyq1, (long)mn);
  CK(cudaGetLastError());
}
// d_F (nGP, modes) = chain of projections of the device arrays d_ins[t] with device factors d_fac[t*nGP + g]
static void proj_dev(const DevFB &d, int nGP, int nterm, const int *dsel, const double *const *d_ins, const double *d_fac,
                     double *d_F) {
  int nyq1 = d.nyq1, nyq2 = d.nyq2, mT = d.mT, nT = d.nT, n2 = 2 * nT, m2 = 2 * nyq1, nA = mT * nT;
  size_t mn = (size_t)nyq1 * nyq2, nct = (size_t)m2 * nT;
  double *amn = (double *)b_amn.get(sizeof(double) * (size_t)nGP * nA);
  double *ct = (double *)b_ct.get(sizeof(double) * (size_t)nGP * nct);
  for (int t = 0; t < nterm; t++) {
    // NT: Ct_g(nyq1 x 2nT) = y_g(nyq1 x nyq2) * bz(2nT x nyq2)^T                (fbase.c gvec_gemm_nt(nyq1, n2, nyq2))
    k_gemm_nn<<<dim3(blocks(nyq1, 128), n2, nGP), 128>>>(nyq1, n2, nyq2, d_ins[t], nyq1, (long)mn, d.bz[bz_of(dsel[t])], n2, 1, 0,
                                                         ct, nyq1, (long)nct);
    // TN: Amn_g(mT x nT) = factor * bt(2nyq1 x mT)^T * Ct_g(2nyq1 x nT)         (fbase.c gvec_gemm_tn(mT, nT, m2, factor))
    k_gemm_tn<<<dim3(blocks(mT, 32), nT, nGP), 32>>>(mT, nT, m2, d.bt[bt_of(dsel[t])], m2, ct, m2, (long)nct,
                                                     d_fac + (size_t)t * nGP, amn, mT, nA);
    k_gather<<<dim3(blocks(d.modes, 128), nGP), 128>>>(nGP, d.modes, nA, d.idx, amn, t == 0, d_F);
    CK(cudaGetLastError());
  }
}

extern "C" void gvec_gpu_eval_IP(const gvec_gpu_fb *fb, int nGP, const double *y_tmp, int nd, const int *dsel,
                                 double *const *outs) {
  const DevFB &d = device_basis(fb);
  size_t mn = (size_t)d.nyq1 * d.nyq2;
  double *ytmp = (double *)b_ytmp.get(sizeof(double) * (size_t)nGP * d.modes);
  double *y = (double *)b_y.get(sizeof(double) * mn * nGP);
  CK(cudaMemcpy(ytmp, y_tmp, sizeof(double) * (size_t)nGP * d.modes, cudaMemcpyHostToDevice));
  double *amn = scatter_amn(d, nGP, ytmp);
  for (int k = 0; k < nd; k++) {
    eval_dev(d, nGP, amn, dsel[k], y);
    CK(cudaMemcpy(outs[k], y, sizeof(double) * mn * nGP, cudaMemcpyDeviceToHost));
  }
}

extern "C" void gvec_gpu_project_IP(const gvec_gpu_fb *fb, int nGP, int nterm, const int *dsel, const double *const *ins,
                                    const double *factors, double *F_GP) {
  const DevFB &d = device_basis(fb);
  size_t mn = (size_t)d.nyq1 * d.nyq2;
  double *y = (double *)b_y.get(sizeof(double) * mn * nGP * (size_t)nterm);
  double *F = (double *)b_f.get(sizeof(double) * (size_t)nGP * d.modes);
  double *fac = (double *)b_fac.get(sizeof(double) * (size_t)nterm * nGP);
  CK(cudaMemcpy(fac, factors, sizeof(double) * (size_t)nterm * nGP, cudaMemcpyHostToDevice));
  const double *dins[8];
  for (int t = 0; t < nterm; t++) {
    dins[t] = y + mn * nGP * (size_t)t;
    CK(cudaMemcpy((void *)dins[t], ins[t], sizeof(double) * mn * nGP, cudaMemcpyHostToDevice));
  }
  proj_dev(d, nGP, nterm, dsel, dins, fac, F);
  CK(cudaMemcpy(F_GP, F, sizeof(double) * (size_t)nGP * d.modes, cudaMemcpyDeviceToHost));
}

// ================================================================================================ step 2: grid
// Pointwise kernels: same formulas as mhd3d_evalfunc.c and hmap.c (axisNB_eval_all_e), but the compiler may fuse
// multiply-adds differently from gcc (rounding level). Point p = i + mn*g, i = theta-index + nyq1*zeta-index.
#define A_(k) A[k][p]
__global__ void k_aux1(int N, int mn, int nyq1, const double *__restrict__ fr, double *const *__restrict__ A,
                       double *bmin, double *bmax) {
  __shared__ double smin[256], smax[256];
  int p = blockIdx.x * blockDim.x + threadIdx.x;
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  if (p < N) {
    const double *f = fr + 25 * ((p % mn) / nyq1);
    const double *T = f, *Np = f + 3, *Bp = f + 6, *Nv = f + 9, *Bv = f + 12, *NxB = f + 15;
    double NN = f[18], NB = f[19], BB = f[20], NpN = f[21], NpB = f[22], BpN = f[23], BpB = f[24];
    double q1 = A_(GA_X1), q2 = A_(GA_X2), dX1_dt = A_(GA_dX1_dthet), dX2_dt = A_(GA_dX2_dthet);
    double dX1_dz = A_(GA_dX1_dzeta), dX2_dz = A_(GA_dX2_dzeta);
    double Tq[3];
    for (int c = 0; c < 3; c++) Tq[c] = T[c] + q1 * Np[c] + q2 * Bp[c];
    double G11 = NN, G21 = NB, G22 = BB;
    double G31 = Nv[0] * Tq[0] + Nv[1] * Tq[1] + Nv[2] * Tq[2];
    double G32 = Bv[0] * Tq[0] + Bv[1] * Tq[1] + Bv[2] * Tq[2];
    double G33 = Tq[0] * Tq[0] + Tq[1] * Tq[1] + Tq[2] * Tq[2];
    double Jh = Tq[0] * NxB[0] + Tq[1] * NxB[1] + Tq[2] * NxB[2];
    A_(GA_Gh11) = G11;
    A_(GA_Gh22) = G22;
    A_(GA_J_h) = Jh;
    A_(GA_Jh_dq1) = Np[0] * NxB[0] + Np[1] * NxB[1] + Np[2] * NxB[2];
    A_(GA_Jh_dq2) = Bp[0] * NxB[0] + Bp[1] * NxB[1] + Bp[2] * NxB[2];
    double t1 = G11 * dX1_dt + G21 * dX2_dt, t2 = G21 * dX1_dt + G22 * dX2_dt;
    double z1 = G11 * dX1_dz + G21 * dX2_dz + G31, z2 = G21 * dX1_dz + G22 * dX2_dz + G32;
    A_(GA_g_t1) = t1; A_(GA_g_t2) = t2; A_(GA_g_z1) = z1; A_(GA_g_z2) = z2;
    A_(GA_g_tt) = dX1_dt * t1 + dX2_dt * t2;
    A_(GA_g_tz) = dX1_dt * z1 + dX2_dt * z2;
    A_(GA_g_zz) = dX1_dz * (z1 + G31) + dX2_dz * (z2 + G32) + G33;
    A_(GA_gtt_dq1) = 0.0;
    A_(GA_gtt_dq2) = 0.0;
    A_(GA_gtz_dq1) = NpN * dX1_dt + NpB * dX2_dt;
    A_(GA_gtz_dq2) = BpN * dX1_dt + BpB * dX2_dt;
    A_(GA_gzz_dq1) = 2.0 * ((Np[0] * Tq[0] + Np[1] * Tq[1] + Np[2] * Tq[2]) + NpN * dX1_dz + NpB * dX2_dz);
    A_(GA_gzz_dq2) = 2.0 * ((Bp[0] * Tq[0] + Bp[1] * Tq[1] + Bp[2] * Tq[2]) + BpN * dX1_dz + BpB * dX2_dz);
    double Jp = A_(GA_dX1_ds) * dX2_dt - A_(GA_dX2_ds) * dX1_dt;
    double det = Jp * Jh;
    A_(GA_J_p) = Jp;
    A_(GA_detJ) = det;
    lo = det; hi = det;
  }
  smin[threadIdx.x] = lo; smax[threadIdx.x] = hi;
  __syncthreads();
  for (int w = blockDim.x / 2; w > 0; w /= 2) {
    if (threadIdx.x < w) {
      smin[threadIdx.x] = fmin(smin[threadIdx.x], smin[threadIdx.x + w]);
      smax[threadIdx.x] = fmax(smax[threadIdx.x], smax[threadIdx.x + w]);
    }
    __syncthreads();
  }
  if (threadIdx.x == 0) { bmin[blockIdx.x] = smin[0]; bmax[blockIdx.x] = smax[0]; }
}
// one block: reduce nb partial minima/maxima to out[0], out[1]
__global__ void k_minmax(int nb, const double *bmin, const double *bmax, double *out) {
  __shared__ double smin[256], smax[256];
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  for (int i = threadIdx.x; i < nb; i += blockDim.x) { lo = fmin(lo, bmin[i]); hi = fmax(hi, bmax[i]); }
  smin[threadIdx.x] = lo; smax[threadIdx.x] = hi;
  __syncthreads();
  for (int w = blockDim.x / 2; w > 0; w /= 2) {
    if (threadIdx.x < w) {
      smin[threadIdx.x] = fmin(smin[threadIdx.x], smin[threadIdx.x + w]);
      smax[threadIdx.x] = fmax(smax[threadIdx.x], smax[threadIdx.x + w]);
    }
    __syncthreads();
  }
  if (threadIdx.x == 0) { out[0] = smin[0]; out[1] = smax[0]; }
}
// eval_aux loop 2; gp = packed (w, pres, chiPrime, phiPrime, phiPrime2) x nGP
__global__ void k_aux2(int N, int mn, int nGP, const double *__restrict__ gp, double *const *__restrict__ A) {
  int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= N) return;
  int g = p / mn;
  double chiP = gp[2 * nGP + g], phiP = gp[3 * nGP + g];
  double bt = chiP - phiP * A_(GA_dLA_dzeta), bz = phiP * (1.0 + A_(GA_dLA_dthet));
  double sJp = 1.0 / A_(GA_J_p), sJh = 1.0 / A_(GA_J_h), sd = sJp * sJh;
  double cbt = (A_(GA_g_tt) * bt + A_(GA_g_tz) * bz) * sd, cbz = (A_(GA_g_tz) * bt + A_(GA_g_zz) * bz) * sd;
  A_(GA_b_thet) = bt; A_(GA_b_zeta) = bz; A_(GA_sJ_p) = sJp; A_(GA_sJ_h) = sJh; A_(GA_sdetJ) = sd;
  A_(GA_sJ_bcov_thet) = cbt; A_(GA_sJ_bcov_zeta) = cbz;
  A_(GA_bbcov_sJ) = bt * cbt + bz * cbz;
}
// per Gauss point g (block): out[g] = sum bbcov_sJ, out[nGP + g] = sum detJ
__global__ void k_energy(int mn, int nGP, double *const *__restrict__ A, double *out) {
  __shared__ double s1[256], s2[256];
  int g = blockIdx.x;
  const double *bb = A[GA_bbcov_sJ] + (size_t)mn * g, *dj = A[GA_detJ] + (size_t)mn * g;
  double a = 0.0, b = 0.0;
  for (int i = threadIdx.x; i < mn; i += blockDim.x) { a += bb[i]; b += dj[i]; }
  s1[threadIdx.x] = a; s2[threadIdx.x] = b;
  __syncthreads();
  for (int w = blockDim.x / 2; w > 0; w /= 2) {
    if (threadIdx.x < w) { s1[threadIdx.x] += s1[threadIdx.x + w]; s2[threadIdx.x] += s2[threadIdx.x + w]; }
    __syncthreads();
  }
  if (threadIdx.x == 0) { out[g] = s1[0]; out[nGP + g] = s2[0]; }
}
// build_precond grid sums, block (g, c): D[g + nGP*c], columns as m->D_buf (mhd3d_evalfunc.c gvec_mhd3d_build_precond)
__global__ void k_precD(int mn, int nGP, const double *__restrict__ gp, double *const *__restrict__ A, double *D) {
  __shared__ double sh[256];
  int g = blockIdx.x, c = blockIdx.y;
  size_t o = (size_t)mn * g;
  const double *bb = A[GA_bbcov_sJ] + o, *sJp = A[GA_sJ_p] + o, *sJh = A[GA_sJ_h] + o, *sd = A[GA_sdetJ] + o;
  const double *bt = A[GA_b_thet] + o, *bz = A[GA_b_zeta] + o;
  int v = c < 10 ? c / 5 : 0, cc = c < 10 ? c % 5 : c;
  const double *dXo_dthet = A[v == 0 ? GA_dX2_dthet : GA_dX1_dthet] + o, *dXo_ds = A[v == 0 ? GA_dX2_ds : GA_dX1_ds] + o;
  const double *Jdq = A[v == 0 ? GA_Jh_dq1 : GA_Jh_dq2] + o, *gtt = A[v == 0 ? GA_gtt_dq1 : GA_gtt_dq2] + o;
  const double *gtz = A[v == 0 ? GA_gtz_dq1 : GA_gtz_dq2] + o, *gzz = A[v == 0 ? GA_gzz_dq1 : GA_gzz_dq2] + o;
  const double *gt = A[v == 0 ? GA_g_t1 : GA_g_t2] + o, *gz = A[v == 0 ? GA_g_z1 : GA_g_z2] + o;
  const double *Gh = A[v == 0 ? GA_Gh11 : GA_Gh22] + o;
  const double *Gzz = A[GA_g_zz] + o, *Gtz = A[GA_g_tz] + o, *Gtt = A[GA_g_tt] + o;
  double sgn = v == 0 ? 1.0 : -1.0, s = 0.0;
  for (int i = threadIdx.x; i < mn; i += blockDim.x) {
    double e;
    if (c >= 10) {
      e = (c == 10 ? Gzz[i] : (c == 11 ? Gtz[i] : Gtt[i])) * sd[i];
    } else if (cc == 4) {  // D_ss
      double t = sJp[i] * dXo_dthet[i];
      e = bb[i] * (t * t);
    } else if (cc == 3) {  // D
      double a = sJh[i] * Jdq[i];
      e = a * (bb[i] * a - sd[i] * (bt[i] * (bt[i] * gtt[i] + 2.0 * bz[i] * gtz[i]) + bz[i] * bz[i] * gzz[i]));
    } else if (cc == 0) {  // D_tt
      double t = sJp[i] * dXo_ds[i];
      e = bb[i] * (t * t) + bt[i] * sd[i] * (sgn * ((2.0 * t) * (bt[i] * gt[i] + bz[i] * gz[i])) + bt[i] * Gh[i]);
    } else if (cc == 1) {  // D_tz
      double t = sJp[i] * dXo_ds[i];
      e = bz[i] * sd[i] * (sgn * ((2.0 * t) * (bt[i] * gt[i] + bz[i] * gz[i])) + bt[i] * 2.0 * Gh[i]);
    } else {  // D_zz
      e = bz[i] * bz[i] * sd[i] * Gh[i];
    }
    s += e;
  }
  sh[threadIdx.x] = s;
  __syncthreads();
  for (int w = blockDim.x / 2; w > 0; w /= 2) {
    if (threadIdx.x < w) sh[threadIdx.x] += sh[threadIdx.x + w];
    __syncthreads();
  }
  if (threadIdx.x == 0) {
    double sw = (1.0 / (double)mn) * gp[g], pp = gp[4 * nGP + g];
    double scale = c < 10 ? sw : (c == 11 ? -2.0 * sw * pp : sw * pp);
    D[g + (size_t)nGP * c] = scale * sh[0];
  }
}
// eval_force coefficients for X1 (v = 0) or X2 (v = 1) into T[0..3] = cY, cYt, cYz, cYs
__global__ void k_force_coef(int N, int mn, int nGP, int v, const double *__restrict__ gp, double mu_0,
                             double *const *__restrict__ A, double *const *__restrict__ T) {
  int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= N) return;
  int g = p / mn;
  double sd = A_(GA_sdetJ), bt = A_(GA_b_thet), bz = A_(GA_b_zeta);
  double dW = 0.5 * A_(GA_bbcov_sJ) * sd + mu_0 * gp[nGP + g];
  double btt = 0.5 * bt * bt * sd, btz = 0.5 * bt * bz * sd, bzz = 0.5 * bz * bz * sd;
  double Jp = A_(GA_J_p), Jh = A_(GA_J_h);
  if (v == 0) {
    T[0][p] = dW * Jp * A_(GA_Jh_dq1) - btt * A_(GA_gtt_dq1) - bzz * A_(GA_gzz_dq1) - btz * 2.0 * A_(GA_gtz_dq1);
    T[1][p] = -(dW * Jh * A_(GA_dX2_ds)) + 2.0 * (-(btt * A_(GA_g_t1)) - btz * A_(GA_g_z1));
    T[2][p] = 2.0 * (-(bzz * A_(GA_g_z1)) - btz * A_(GA_g_t1));
    T[3][p] = dW * Jh * A_(GA_dX2_dthet);
  } else {
    T[0][p] = dW * Jp * A_(GA_Jh_dq2) - btt * A_(GA_gtt_dq2) - bzz * A_(GA_gzz_dq2) - btz * 2.0 * A_(GA_gtz_dq2);
    T[1][p] = dW * Jh * A_(GA_dX1_ds) + 2.0 * (-(btt * A_(GA_g_t2)) - btz * A_(GA_g_z2));
    T[2][p] = 2.0 * (-(bzz * A_(GA_g_z2)) - btz * A_(GA_g_t2));
    T[3][p] = -(dW * Jh * A_(GA_dX1_dthet));
  }
}
#undef A_

namespace {
struct DevGrid {
  const void *key = nullptr;
  int nGP = 0, mn = 0, nyq1 = 0, nyq2 = 0;
  double *a[GA_N] = {}, *t[4] = {};
  double **tabA = nullptr, **tabT = nullptr;  // device copies of the pointer tables
  double *frame = nullptr, *gp = nullptr, *red = nullptr, *small = nullptr;
  int nred = 0;
};
DevGrid g_grid;
Buf b_stage_up, b_stage_dn;  // device staging for packed uploads/downloads
std::vector<double> h_stage;  // host staging

void grid_free() {
  DevGrid &G = g_grid;
  if (!G.key) return;
  for (int k = 0; k < GA_N; k++) cudaFree(G.a[k]);
  for (int k = 0; k < 4; k++) cudaFree(G.t[k]);
  cudaFree(G.tabA); cudaFree(G.tabT); cudaFree(G.frame); cudaFree(G.gp); cudaFree(G.red); cudaFree(G.small);
  G = DevGrid();
}

DevGrid &device_grid(const gvec_gpu_grid *H) {
  DevGrid &G = g_grid;
  if (G.key == H->key && G.nGP == H->nGP && G.mn == H->mn_IP && G.nyq1 == H->nyq1 && G.nyq2 == H->nyq2) return G;
  grid_free();
  G.key = H->key; G.nGP = H->nGP; G.mn = H->mn_IP; G.nyq1 = H->nyq1; G.nyq2 = H->nyq2;
  size_t N = (size_t)G.mn * G.nGP;
  for (int k = 0; k < GA_N; k++) CK(cudaMalloc(&G.a[k], sizeof(double) * N));
  for (int k = 0; k < 4; k++) CK(cudaMalloc(&G.t[k], sizeof(double) * N));
  CK(cudaMalloc(&G.tabA, sizeof(double *) * GA_N));
  CK(cudaMalloc(&G.tabT, sizeof(double *) * 4));
  CK(cudaMemcpy(G.tabA, G.a, sizeof(double *) * GA_N, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(G.tabT, G.t, sizeof(double *) * 4, cudaMemcpyHostToDevice));
  G.frame = upload(H->frame, (size_t)25 * G.nyq2);
  CK(cudaMalloc(&G.gp, sizeof(double) * 5 * (size_t)G.nGP));
  G.nred = (int)blocks((int)N, 256);
  CK(cudaMalloc(&G.red, sizeof(double) * 2 * (size_t)G.nred));
  CK(cudaMalloc(&G.small, sizeof(double) * 16 * (size_t)(G.nGP > 1 ? G.nGP : 1)));
  return G;
}
// upload the profile values at the Gauss points (they can change between runs of the same size)
void upload_gp(DevGrid &G, const gvec_gpu_grid *H) {
  int n = G.nGP;
  h_stage.resize((size_t)5 * n);
  memcpy(&h_stage[0], H->w_GP, sizeof(double) * n);
  memcpy(&h_stage[n], H->pres_GP, sizeof(double) * n);
  memcpy(&h_stage[2 * n], H->chiPrime_GP, sizeof(double) * n);
  memcpy(&h_stage[3 * n], H->phiPrime_GP, sizeof(double) * n);
  memcpy(&h_stage[4 * n], H->phiPrime2_GP, sizeof(double) * n);
  CK(cudaMemcpy(G.gp, h_stage.data(), sizeof(double) * 5 * n, cudaMemcpyHostToDevice));
}
// pack several host arrays into one upload; returns the device pointers of the parts
void upload_packed(int np, const double *const *h, const size_t *n, double **d) {
  size_t tot = 0;
  for (int k = 0; k < np; k++) tot += n[k];
  h_stage.resize(tot);
  double *base = (double *)b_stage_up.get(sizeof(double) * tot);
  size_t o = 0;
  for (int k = 0; k < np; k++) { memcpy(&h_stage[o], h[k], sizeof(double) * n[k]); d[k] = base + o; o += n[k]; }
  CK(cudaMemcpy(base, h_stage.data(), sizeof(double) * tot, cudaMemcpyHostToDevice));
}
}  // namespace

extern "C" void gvec_gpu_grid_forget(const void *key) {
  if (g_grid.key == key) grid_free();
}

extern "C" void gvec_gpu_aux_A(const gvec_gpu_grid *H, const gvec_gpu_fb *f1, const gvec_gpu_fb *f2, const double *y1,
                               const double *y1s, const double *y2, const double *y2s, double minmax[2]) {
  DevGrid &G = device_grid(H);
  upload_gp(G, H);
  const DevFB &d1 = device_basis(f1);
  const DevFB &d2 = device_basis(f2);
  size_t n1 = (size_t)G.nGP * d1.modes, n2 = (size_t)G.nGP * d2.modes;
  const double *hp[4] = {y1, y1s, y2, y2s};
  size_t np[4] = {n1, n1, n2, n2};
  double *dy[4];
  upload_packed(4, hp, np, dy);
  double *amn = scatter_amn(d1, G.nGP, dy[0]);
  eval_dev(d1, G.nGP, amn, GVEC_GPU_VAL, G.a[GA_X1]);
  eval_dev(d1, G.nGP, amn, GVEC_GPU_DTHET, G.a[GA_dX1_dthet]);
  eval_dev(d1, G.nGP, amn, GVEC_GPU_DZETA, G.a[GA_dX1_dzeta]);
  amn = scatter_amn(d1, G.nGP, dy[1]);
  eval_dev(d1, G.nGP, amn, GVEC_GPU_VAL, G.a[GA_dX1_ds]);
  amn = scatter_amn(d2, G.nGP, dy[2]);
  eval_dev(d2, G.nGP, amn, GVEC_GPU_VAL, G.a[GA_X2]);
  eval_dev(d2, G.nGP, amn, GVEC_GPU_DTHET, G.a[GA_dX2_dthet]);
  eval_dev(d2, G.nGP, amn, GVEC_GPU_DZETA, G.a[GA_dX2_dzeta]);
  amn = scatter_amn(d2, G.nGP, dy[3]);
  eval_dev(d2, G.nGP, amn, GVEC_GPU_VAL, G.a[GA_dX2_ds]);
  int N = G.mn * G.nGP;
  k_aux1<<<G.nred, 256>>>(N, G.mn, G.nyq1, G.frame, G.tabA, G.red, G.red + G.nred);
  k_minmax<<<1, 256>>>(G.nred, G.red, G.red + G.nred, G.small);
  CK(cudaGetLastError());
  CK(cudaMemcpy(minmax, G.small, sizeof(double) * 2, cudaMemcpyDeviceToHost));
}

extern "C" void gvec_gpu_aux_B(const gvec_gpu_grid *H, const gvec_gpu_fb *fL, const double *yL) {
  DevGrid &G = device_grid(H);
  const DevFB &dL = device_basis(fL);
  const double *hp[1] = {yL};
  size_t np[1] = {(size_t)G.nGP * dL.modes};
  double *dy[1];
  upload_packed(1, hp, np, dy);
  double *amn = scatter_amn(dL, G.nGP, dy[0]);
  eval_dev(dL, G.nGP, amn, GVEC_GPU_DTHET, G.a[GA_dLA_dthet]);
  eval_dev(dL, G.nGP, amn, GVEC_GPU_DZETA, G.a[GA_dLA_dzeta]);
  int N = G.mn * G.nGP;
  k_aux2<<<blocks(N, 256), 256>>>(N, G.mn, G.nGP, G.gp, G.tabA);
  CK(cudaGetLastError());
}

extern "C" void gvec_gpu_energy(const gvec_gpu_grid *H, double *Wmag_GP, double *Vprime_GP) {
  DevGrid &G = device_grid(H);
  k_energy<<<G.nGP, 256>>>(G.mn, G.nGP, G.tabA, G.small);
  CK(cudaGetLastError());
  h_stage.resize((size_t)2 * G.nGP);
  CK(cudaMemcpy(h_stage.data(), G.small, sizeof(double) * 2 * G.nGP, cudaMemcpyDeviceToHost));
  memcpy(Wmag_GP, &h_stage[0], sizeof(double) * G.nGP);
  memcpy(Vprime_GP, &h_stage[G.nGP], sizeof(double) * G.nGP);
}

extern "C" void gvec_gpu_precond_D(const gvec_gpu_grid *H, double *D) {
  DevGrid &G = device_grid(H);
  double *dD = (double *)b_stage_dn.get(sizeof(double) * 13 * (size_t)G.nGP);
  k_precD<<<dim3(G.nGP, 13), 256>>>(G.mn, G.nGP, G.gp, G.tabA, dD);
  CK(cudaGetLastError());
  CK(cudaMemcpy(D, dD, sizeof(double) * 13 * (size_t)G.nGP, cudaMemcpyDeviceToHost));
}

extern "C" void gvec_gpu_force(const gvec_gpu_grid *H, const gvec_gpu_fb *f1, const gvec_gpu_fb *f2, const gvec_gpu_fb *fL,
                               double *F1, double *F1s, double *F2, double *F2s, double *FL) {
  DevGrid &G = device_grid(H);
  const DevFB &d1 = device_basis(f1);
  const DevFB &d2 = device_basis(f2);
  const DevFB &dL = device_basis(fL);
  int nGP = G.nGP, N = G.mn * nGP;
  // factors: X (wg, 3 terms), Fds (wg), LA (wgL, -wgL)
  h_stage.resize((size_t)5 * nGP);
  for (int g = 0; g < nGP; g++) {
    double wg = H->w_GP[g] * H->dthet_dzeta, wl = H->phiPrime_GP[g] * H->w_GP[g] * H->dthet_dzeta;
    h_stage[g] = wg; h_stage[nGP + g] = wg; h_stage[2 * nGP + g] = wg;
    h_stage[3 * nGP + g] = wl; h_stage[4 * nGP + g] = -wl;
  }
  double *fac = (double *)b_fac.get(sizeof(double) * 5 * (size_t)nGP);
  CK(cudaMemcpy(fac, h_stage.data(), sizeof(double) * 5 * nGP, cudaMemcpyHostToDevice));
  size_t s1 = (size_t)nGP * d1.modes, s2 = (size_t)nGP * d2.modes, sL = (size_t)nGP * dL.modes, tot = 2 * s1 + 2 * s2 + sL;
  double *out = (double *)b_stage_dn.get(sizeof(double) * tot);
  double *o1 = out, *o1s = o1 + s1, *o2 = o1s + s1, *o2s = o2 + s2, *oL = o2s + s2;
  const int dv3[3] = {GVEC_GPU_VAL, GVEC_GPU_DTHET, GVEC_GPU_DZETA}, dv1[1] = {GVEC_GPU_VAL};
  for (int v = 0; v < 2; v++) {
    k_force_coef<<<blocks(N, 256), 256>>>(N, G.mn, nGP, v, G.gp, 0.0 + H->mu_0, G.tabA, G.tabT);
    CK(cudaGetLastError());
    const DevFB &d = v == 0 ? d1 : d2;
    const double *ins3[3] = {G.t[0], G.t[1], G.t[2]}, *ins1[1] = {G.t[3]};
    proj_dev(d, nGP, 3, dv3, ins3, fac, v == 0 ? o1 : o2);
    proj_dev(d, nGP, 1, dv1, ins1, fac, v == 0 ? o1s : o2s);
  }
  const int dvL[2] = {GVEC_GPU_DZETA, GVEC_GPU_DTHET};
  const double *insL[2] = {G.a[GA_sJ_bcov_thet], G.a[GA_sJ_bcov_zeta]};
  proj_dev(dL, nGP, 2, dvL, insL, fac + 3 * (size_t)nGP, oL);
  h_stage.resize(tot);
  CK(cudaMemcpy(h_stage.data(), out, sizeof(double) * tot, cudaMemcpyDeviceToHost));
  memcpy(F1, &h_stage[0], sizeof(double) * s1);
  memcpy(F1s, &h_stage[s1], sizeof(double) * s1);
  memcpy(F2, &h_stage[2 * s1], sizeof(double) * s2);
  memcpy(F2s, &h_stage[2 * s1 + s2], sizeof(double) * s2);
  memcpy(FL, &h_stage[2 * s1 + 2 * s2], sizeof(double) * sL);
}

extern "C" void gvec_gpu_grid_to_host(const gvec_gpu_grid *H, double *const *host) {
  DevGrid &G = device_grid(H);
  size_t N = (size_t)G.mn * G.nGP;
  for (int k = 0; k < GA_N; k++) CK(cudaMemcpy(host[k], G.a[k], sizeof(double) * N, cudaMemcpyDeviceToHost));
}
