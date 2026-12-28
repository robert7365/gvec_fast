#ifndef GVEC_VECMATH_H
#define GVEC_VECMATH_H
/* gfortran pre-includes glibc's math-vector-fortran.h, so the Fortran GVEC build vectorizes SIN, COS, EXP and
 * ** (pow) loops with the libmvec SIMD routines (_ZGVdN4v_sin, _ZGVbN2v_sin, ...), which round differently
 * from the scalar libm functions (up to a few ulp). Declaring the same SIMD variants here lets gcc make the
 * same choice in the C port (requires -fopenmp-simd and linking libmvec). Define GVEC_NO_LIBMVEC to disable. */
#include <math.h>
#if defined(__x86_64__) && defined(GVEC_LIBMVEC)
#pragma omp declare simd notinbranch
extern double sin(double);
#pragma omp declare simd notinbranch
extern double cos(double);
#pragma omp declare simd notinbranch
extern double exp(double);
#pragma omp declare simd notinbranch
extern double pow(double, double);
#endif

#include "gvec_util.h"
/* DOT_PRODUCT(a,b) / SUM(a*b) on rank-1 arrays as compiled by gfortran -O3 -march=native (AVX2): the reduction
 * is vectorized in-order, i.e. the products are rounded and added one after the other (blocks of 4, then 2),
 * and only an odd last element is fused (vfmadd231sd). Seen in fbase_evalDOF_x and bsplProfile_eval_at_rho2. */
static inline double gvec_fdot_acc(double s, int n, const double *a, int inca, const double *b, int incb);
static inline double gvec_fdot(int n, const double *a, int inca, const double *b, int incb) {
  return gvec_fdot_acc(0.0, n, a, inca, b, incb);
}
/* the same reduction continued from an accumulator s (SUM over a 2-D array: one inner loop per column) */
static inline double gvec_fdot_acc(double s, int n, const double *a, int inca, const double *b, int incb) {
  int i = 0;
  for (; i + 1 < n; i += 2) {
    double p0 = a[(long)inca * i] * b[(long)incb * i], p1 = a[(long)inca * (i + 1)] * b[(long)incb * (i + 1)];
    GVEC_NOFUSE(p0); GVEC_NOFUSE(p1);
    s = s + p0;
    s = s + p1;
  }
  if (i < n) s = fma(a[(long)inca * i], b[(long)incb * i], s);
  return s;
}
#endif
