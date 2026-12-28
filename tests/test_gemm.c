/* gemm.c against netlib DGEMM: results must be bit-identical. Also times both on the lr_fixiota shapes. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "gemm.h"
#include "linalg.h"

static double rnd(void) { return (double)rand() / RAND_MAX * 2.0 - 1.0; }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static int check(const char *what, int m, int n, int k, int ta, int tb, double alpha) {
  int asz = (ta ? k * m : m * k), bsz = (tb ? n * k : k * n);
  double *A = malloc(8 * asz), *B = malloc(8 * bsz), *C1 = malloc(8 * m * n), *C2 = malloc(8 * m * n);
  for (int i = 0; i < asz; i++) A[i] = (rand() % 5 == 0) ? 0.0 : rnd() * 1e3;
  for (int i = 0; i < bsz; i++) B[i] = (rand() % 5 == 0) ? 0.0 : rnd();
  for (int i = 0; i < m * n; i++) C1[i] = C2[i] = 7.0;
  double zero = 0.0;
  int lda = ta ? k : m, ldb = tb ? n : k;
  dgemm_(ta ? "T" : "N", tb ? "T" : "N", &m, &n, &k, &alpha, A, &lda, B, &ldb, &zero, C1, &m, 1, 1);
  if (ta) gvec_gemm_tn(m, n, k, alpha, A, lda, B, ldb, C2, m);
  else if (tb) gvec_gemm_nt(m, n, k, A, lda, B, ldb, C2, m);
  else gvec_gemm_nn(m, n, k, A, lda, B, ldb, C2, m);
#ifdef GVEC_FAST_GEMM
  /* FMA build: not bit-identical; require agreement to a few ulp relative to the sum of |terms| */
  int bad = 0;
  for (int i = 0; i < m * n; i++) {
    double d = C1[i] - C2[i], s = 0.0;
    for (int l = 0; l < k; l++) s += 1e3 * 1.0; /* |A|<=1e3, |B|<=1, bound of one term */
    if (d < 0) d = -d;
    if (d > 4e-16 * s) bad = 1;
  }
#else
  int bad = memcmp(C1, C2, 8 * (size_t)m * n) != 0;
#endif
  if (bad) printf("FAIL %s m=%d n=%d k=%d\n", what, m, n, k);
  free(A); free(B); free(C1); free(C2);
  return bad;
}

static void timing(const char *what, int m, int n, int k, int ta, int tb) {
  int asz = m * k, bsz = k * n, reps = 20000;
  double *A = malloc(8 * asz), *B = malloc(8 * bsz), *C = malloc(8 * m * n), one = 1.0, zero = 0.0;
  for (int i = 0; i < asz; i++) A[i] = rnd();
  for (int i = 0; i < bsz; i++) B[i] = rnd();
  int lda = ta ? k : m, ldb = tb ? n : k;
  double t0 = now();
  for (int r = 0; r < reps; r++) dgemm_(ta ? "T" : "N", tb ? "T" : "N", &m, &n, &k, &one, A, &lda, B, &ldb, &zero, C, &m, 1, 1);
  double t1 = now();
  for (int r = 0; r < reps; r++) {
    if (ta) gvec_gemm_tn(m, n, k, 1.0, A, lda, B, ldb, C, m);
    else if (tb) gvec_gemm_nt(m, n, k, A, lda, B, ldb, C, m);
    else gvec_gemm_nn(m, n, k, A, lda, B, ldb, C, m);
  }
  double t2 = now();
  printf("%-22s netlib %8.2f us  gemm.c %8.2f us  speedup %.1fx\n", what, (t1 - t0) / reps * 1e6, (t2 - t1) / reps * 1e6,
         (t1 - t0) / (t2 - t1));
  free(A); free(B); free(C);
}

int main(void) {
  int fails = 0;
  srand(1);
  for (int m = 1; m <= 40; m += 3)
    for (int n = 1; n <= 40; n += 5)
      for (int k = 1; k <= 40; k += 7) {
        fails += check("NN", m, n, k, 0, 0, 1.0);
        fails += check("NT", m, n, k, 0, 1, 1.0);
        fails += check("TN", m, n, k, 1, 0, 0.0123 * m);
      }
  fails += check("NN lr eval1", 26, 17, 8, 0, 0, 1.0);
  fails += check("NN lr eval2", 13, 353, 34, 0, 0, 1.0);
  fails += check("NT lr proj1", 13, 34, 353, 0, 1, 1.0);
  fails += check("TN lr proj2", 8, 17, 26, 1, 0, 0.5);
#ifdef GVEC_FAST_GEMM
  printf("%s (%d failures), FMA build: agreement to rounding level, not bit-identical\n", fails ? "FAIL" : "PASS", fails);
#else
  printf("%s (%d failures)\n", fails ? "FAIL" : "PASS bit-identical", fails);
#endif
  /* lr_fixiota shapes: nyq=(13,353), mT=8, nT=17 */
  timing("NN 26x17x8", 26, 17, 8, 0, 0);
  timing("NN 13x353x34", 13, 353, 34, 0, 0);
  timing("NT 13x34x353", 13, 34, 353, 0, 1);
  timing("TN 8x17x26", 8, 17, 26, 1, 0);
  return fails != 0;
}
