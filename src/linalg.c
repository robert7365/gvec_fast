#include "linalg.h"
#include "gvec_util.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

void la_inv(int n, const double *A, double *Ainv) {
  int info, *ipiv = gvec_malloc(sizeof(int) * (size_t)n);
  double *work = gvec_malloc(sizeof(double) * (size_t)n);
  memcpy(Ainv, A, sizeof(double) * (size_t)n * (size_t)n);
  dgetrf_(&n, &n, Ainv, &n, ipiv, &info);
  if (info) GVEC_ABORT(NULL, "Matrix is numerically singular!");
  dgetri_(&n, Ainv, &n, ipiv, work, &n, &info);
  if (info) GVEC_ABORT(NULL, "Matrix inversion failed!");
  free(ipiv); free(work);
}

void la_solve(int n, const double *A, int nrhs, const double *rhs, double *x) {
  int info, *ipiv = gvec_malloc(sizeof(int) * (size_t)n);
  double *At = gvec_malloc(sizeof(double) * (size_t)n * (size_t)n);
  memcpy(At, A, sizeof(double) * (size_t)n * (size_t)n);
  memcpy(x, rhs, sizeof(double) * (size_t)n * (size_t)nrhs);
  dgetrf_(&n, &n, At, &n, ipiv, &info);
  if (info) GVEC_ABORT(NULL, "Matrix is numerically singular!");
  dgetrs_("N", &n, &nrhs, At, &n, ipiv, x, &n, &info, 1);
  if (info) GVEC_ABORT(NULL, "Matrix solve does not work!");
  free(ipiv); free(At);
}

void la_getLU(int n, const double *A, double *L, double *U) {
  int info, *ipiv = gvec_malloc(sizeof(int) * (size_t)n);
  double *At = gvec_malloc(sizeof(double) * (size_t)n * (size_t)n);
  memcpy(At, A, sizeof(double) * (size_t)n * (size_t)n);
  dgetrf_(&n, &n, At, &n, ipiv, &info);
  if (info) GVEC_ABORT(NULL, "Matrix is numerically singular!");
#define M(a, i, j) a[((i) - 1) + (size_t)n * ((j) - 1)]
  for (int i = 1; i <= n; i++)
    for (int j = 1; j <= n; j++) {
      M(U, i, j) = (j >= i) ? M(At, i, j) : 0.0;
      M(L, i, j) = (j < i) ? M(At, i, j) : (i == j ? 1.0 : 0.0);
    }
  /* pivoting of rows in L, backwards */
  for (int i = n; i >= 1; i--)
    for (int j = 1; j <= n; j++) {
      double t = M(L, i, j);
      M(L, i, j) = M(L, ipiv[i - 1], j);
      M(L, ipiv[i - 1], j) = t;
    }
  /* CHECK: SUM(ABS(MATMUL(L,U)-A)) > 1e-12*n*n */
  double s = 0.0;
  for (int j = 1; j <= n; j++)
    for (int i = 1; i <= n; i++) {
      double c = 0.0;
      for (int k = 1; k <= n; k++) c += M(L, i, k) * M(U, k, j);
      s += fabs(c - M(A, i, j));
    }
  if (s > 1e-12 * n * n) GVEC_ABORT(NULL, "A=L*U decomposition not correct");
#undef M
  free(ipiv); free(At);
}
