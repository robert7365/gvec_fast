#ifndef GVEC_LAMBDA_SOLVE_H
#define GVEC_LAMBDA_SOLVE_H
/* Lambda on one flux surface from the weak form of J^s=0 (src/functionals/mhd3d/lambda_solve.F90, v1.5.1). */
#include "fbase.h"
#include "hmap.h"

extern int gvec_n_warnings_occured; /* MODgvec_Globals: n_warnings_occured */

/* hmap_xv: auxiliary variables at the zeta of every X1 interpolation point (mn_IP). X1, X2: (nBase, modes). */
void gvec_lambda_solve(double spos_in, const gvec_hmap *h, const gvec_hmap_aux *hmap_xv, const gvec_base *X1_base,
                       const gvec_base *X2_base, const gvec_fbase *LA_fbase, const double *X1, const double *X2,
                       double *LA_s, double phiPrime_s, double chiPrime_s);
void gvec_lambda_setup_and_solve(const gvec_fbase *LA_fbase, double phiPrime_s, double chiPrime_s, const double *gam_tt,
                                 const double *gam_tz, const double *gam_zz, double *LA_s);

#endif
