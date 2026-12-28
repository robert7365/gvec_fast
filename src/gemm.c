/* Small dense matrix products for the Fourier tensor-product evaluation (fbase.c).
 *
 * Bit-identical replacements for the three netlib DGEMM cases used by GVEC (reference BLAS 3.12, no FMA):
 *   NN, NT : C(:,j) = 0; for l: C(i,j) += (alpha*B(l,j)) * A(i,l)       (alpha = 1, beta = 0)
 *   TN     : C(i,j) = alpha * (sequential sum over l of A(l,i)*B(l,j))  (beta = 0)
 * The summation order over l is kept for every output element, so the results equal the netlib ones bit for bit.
 * The speed comes from keeping a tile of C in registers over the whole l loop (netlib loads and stores C for every l)
 * and from vectorising over independent rows. With GVEC_FAST_GEMM=OFF this file is compiled with -ffp-contract=off
 * (CMakeLists.txt): the netlib library has no FMA, a fused multiply-add would change the last bit. With GVEC_FAST_GEMM=ON
 * (default) the compiler fuses multiply and add (-ffp-contract=fast, needs -march=native with FMA); the summation order
 * is unchanged, only the rounding of each term differs from netlib. */
#include <stddef.h>
#include <stdlib.h>
#include "gemm.h"

typedef double v4d __attribute__((vector_size(32), aligned(8))); /* 4 doubles, unaligned access allowed */

/* One register tile: NV vectors (4 rows each) x NQ columns of C, summed over l in order.
 * Multiply and add stay separate operations (no FMA), like the netlib library. */
static inline __attribute__((always_inline)) void tile(int NV, int NQ, int k, const double *A, int lda,
                                                       const double *B, int sbl, int sbj, double *C, int ldc) {
  v4d c[2][4];
  for (int v = 0; v < NV; v++)
    for (int q = 0; q < NQ; q++) c[v][q] = (v4d){0.0, 0.0, 0.0, 0.0};
  for (int l = 0; l < k; l++) {
    v4d a[2];
    for (int v = 0; v < NV; v++) a[v] = *(const v4d *)(A + 4 * v + (size_t)l * lda);
    for (int q = 0; q < NQ; q++) {
      double t = B[(size_t)l * sbl + (size_t)q * sbj];
      v4d tv = {t, t, t, t};
      for (int v = 0; v < NV; v++) c[v][q] += tv * a[v];
    }
  }
  for (int v = 0; v < NV; v++)
    for (int q = 0; q < NQ; q++) *(v4d *)(C + 4 * v + (size_t)q * ldc) = c[v][q];
}

/* C(m x n) = A(m x k) * B(k x n); B element (l,j) is B[l*sbl + j*sbj] (NN: sbl=1, sbj=ldb; NT: sbl=ldb, sbj=1) */
static inline void gemm_axpy_form(int m, int n, int k, const double *restrict A, int lda, const double *restrict B,
                                  int sbl, int sbj, double *restrict C, int ldc) {
  /* The last r = m mod 4 rows are done as one zero-padded 4-row vector tile (a scalar sum is latency bound). The padded
   * rows compute 0 and are discarded; the valid rows are summed in the same order, so the results do not change. */
  int i4 = m & ~3, r = m & 3;
  double apad_s[4 * 512], *apad = apad_s;
  if (r) {
    if (4 * (size_t)k > sizeof apad_s / sizeof(double)) apad = malloc(sizeof(double) * 4 * (size_t)k);
    for (int l = 0; l < k; l++)
      for (int ii = 0; ii < 4; ii++) apad[ii + 4 * (size_t)l] = ii < r ? A[i4 + ii + (size_t)l * lda] : 0.0;
  }
  for (int j = 0; j < n; j += 4) {
    int nq = n - j < 4 ? n - j : 4;
    const double *Bj = B + (size_t)j * sbj;
    double *Cj = C + (size_t)j * ldc;
    int i = 0;
    if (nq == 4) {
      for (; i + 8 <= m; i += 8) tile(2, 4, k, A + i, lda, Bj, sbl, sbj, Cj + i, ldc);
      for (; i + 4 <= m; i += 4) tile(1, 4, k, A + i, lda, Bj, sbl, sbj, Cj + i, ldc);
      if (r) {
        double cpad[16];
        tile(1, 4, k, apad, 4, Bj, sbl, sbj, cpad, 4);
        for (int q = 0; q < 4; q++)
          for (int ii = 0; ii < r; ii++) Cj[i4 + ii + (size_t)q * ldc] = cpad[ii + 4 * q];
      }
    } else {
      for (; i + 8 <= m; i += 8)
        for (int q = 0; q < nq; q++) tile(2, 1, k, A + i, lda, Bj + (size_t)q * sbj, sbl, sbj, Cj + i + (size_t)q * ldc, ldc);
      for (; i + 4 <= m; i += 4)
        for (int q = 0; q < nq; q++) tile(1, 1, k, A + i, lda, Bj + (size_t)q * sbj, sbl, sbj, Cj + i + (size_t)q * ldc, ldc);
      if (r)
        for (int q = 0; q < nq; q++) {
          double cpad[4];
          tile(1, 1, k, apad, 4, Bj + (size_t)q * sbj, sbl, sbj, cpad, 4);
          for (int ii = 0; ii < r; ii++) Cj[i4 + ii + (size_t)q * ldc] = cpad[ii];
        }
    }
  }
  if (apad != apad_s) free(apad);
}

void gvec_gemm_nn(int m, int n, int k, const double *A, int lda, const double *B, int ldb, double *C, int ldc) {
  gemm_axpy_form(m, n, k, A, lda, B, 1, ldb, C, ldc);
}

void gvec_gemm_nt(int m, int n, int k, const double *A, int lda, const double *B, int ldb, double *C, int ldc) {
  gemm_axpy_form(m, n, k, A, lda, B, ldb, 1, C, ldc);
}

/* C(m x n) = alpha * A(k x m)^T * B(k x n) */
void gvec_gemm_tn(int m, int n, int k, double alpha, const double *restrict A, int lda, const double *restrict B,
                  int ldb, double *restrict C, int ldc) {
  const int TI = 4, TJ = 4;
  for (int j = 0; j < n; j += TJ) {
    int nj = n - j < TJ ? n - j : TJ;
    for (int i = 0; i < m; i += TI) {
      int ni = m - i < TI ? m - i : TI;
      double acc[4][4];
      for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) acc[a][b] = 0.0;
      if (ni == TI && nj == TJ) {
        const double *a0 = A + (size_t)i * lda, *a1 = a0 + lda, *a2 = a1 + lda, *a3 = a2 + lda;
        const double *b0 = B + (size_t)j * ldb, *b1 = b0 + ldb, *b2 = b1 + ldb, *b3 = b2 + ldb;
        for (int l = 0; l < k; l++) {
          double x0 = a0[l], x1 = a1[l], x2 = a2[l], x3 = a3[l];
          double y0 = b0[l], y1 = b1[l], y2 = b2[l], y3 = b3[l];
          acc[0][0] += x0 * y0; acc[1][0] += x1 * y0; acc[2][0] += x2 * y0; acc[3][0] += x3 * y0;
          acc[0][1] += x0 * y1; acc[1][1] += x1 * y1; acc[2][1] += x2 * y1; acc[3][1] += x3 * y1;
          acc[0][2] += x0 * y2; acc[1][2] += x1 * y2; acc[2][2] += x2 * y2; acc[3][2] += x3 * y2;
          acc[0][3] += x0 * y3; acc[1][3] += x1 * y3; acc[2][3] += x2 * y3; acc[3][3] += x3 * y3;
        }
      } else {
        for (int b = 0; b < nj; b++)
          for (int a = 0; a < ni; a++) {
            double s = 0.0;
            for (int l = 0; l < k; l++) s += A[l + (size_t)(i + a) * lda] * B[l + (size_t)(j + b) * ldb];
            acc[a][b] = s;
          }
      }
      for (int b = 0; b < nj; b++)
        for (int a = 0; a < ni; a++) C[i + a + (size_t)(j + b) * ldc] = alpha * acc[a][b];
    }
  }
}
