#ifndef GVEC_GEMM_H
#define GVEC_GEMM_H
/* Column-major products, bit-identical to netlib DGEMM with alpha=1 (NN, NT) and beta=0; see gemm.c. */
void gvec_gemm_nn(int m, int n, int k, const double *A, int lda, const double *B, int ldb, double *C, int ldc);
void gvec_gemm_nt(int m, int n, int k, const double *A, int lda, const double *B, int ldb, double *C, int ldc);
void gvec_gemm_tn(int m, int n, int k, double alpha, const double *A, int lda, const double *B, int ldb, double *C,
                  int ldc);
#endif
