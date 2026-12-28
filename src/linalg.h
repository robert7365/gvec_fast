#ifndef GVEC_LINALG_H
#define GVEC_LINALG_H
/* LAPACK/BLAS (Fortran ABI, same netlib libraries as the Fortran build) and port of MODgvec_LinAlg
 * (src/globals/linalg.F90). All matrices are column-major n x n (lda = n). */
#include <stddef.h>

void dgetrf_(const int *m, const int *n, double *a, const int *lda, int *ipiv, int *info);
void dgetrs_(const char *tr, const int *n, const int *nrhs, const double *a, const int *lda, const int *ipiv,
             double *b, const int *ldb, int *info, size_t);
void dgetri_(const int *n, double *a, const int *lda, const int *ipiv, double *work, const int *lwork, int *info);
void dgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double *ab, const int *ldab, int *ipiv,
             int *info);
void dgbtrs_(const char *tr, const int *n, const int *kl, const int *ku, const int *nrhs, const double *ab,
             const int *ldab, const int *ipiv, double *b, const int *ldb, int *info, size_t);
void dgemv_(const char *tr, const int *m, const int *n, const double *alpha, const double *a, const int *lda,
            const double *x, const int *incx, const double *beta, double *y, const int *incy, size_t);
void dgemm_(const char *ta, const char *tb, const int *m, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *b, const int *ldb, const double *beta, double *c,
            const int *ldc, size_t, size_t);

/* INV(A): Ainv = A^{-1} via DGETRF + DGETRI (lwork = n) */
void la_inv(int n, const double *A, double *Ainv);
/* SOLVE(A,RHS) with RHS of length n*nrhs (nRHS = size(RHS)/n): DGETRF + DGETRS('N') */
void la_solve(int n, const double *A, int nrhs, const double *rhs, double *x);
/* getLU without P: A = L*U with L = P*L (rows of L permuted backwards) */
void la_getLU(int n, const double *A, double *L, double *U);

#endif
