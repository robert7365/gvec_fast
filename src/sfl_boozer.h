#ifndef GVEC_SFL_BOOZER_H
#define GVEC_SFL_BOOZER_H
/* Boozer transform: port of MODgvec_SFL_Boozer (src/transform_sfl/sfl_boozer.F90, GVEC v1.5.1), of NewtonRoot2D
 * (src/globals/newton.F90) and of the pygvec entry points init_boozer, get_boozer, evaluate_boozer_list_tz_all
 * (src/pygvec/state.F90).
 *   theta_B = theta + lambda + iota*nu,   zeta_B = zeta + nu
 * Arrays are Fortran column-major; lambda and nu are (modes, nrho). */
#include "fbase.h"
#include "hmap.h"
#include "mhd3d.h"
#include "sol_var.h"

typedef struct gvec_sfl_boozer {
  int initialized, nrho, relambda;
  gvec_fbase nu_fbase;
  double *rho_pos, *iota, *phiPrime; /* (nrho) */
  double *lambda, *nu;               /* (modes, nrho) */
  const gvec_hmap *hmap;             /* borrowed from the MHD3D state; only used by gvec_sfl_boozer_get */
  gvec_hmap_aux *hmap_xv;            /* (mn_IP) */
} gvec_sfl_boozer;

/* sfl_boozer_new. sin_cos: Fortran string ("_sin_", "_cos_", "_sincos_", substring test as in the Fortran) */
gvec_sfl_boozer *gvec_sfl_boozer_new(const int mn_max[2], const int mn_nyq[2], int nfp, const char *sin_cos,
                                     const gvec_hmap *hmap, int nrho, const double *rho_pos, const double *iota,
                                     const double *phiPrime, int relambda);
void gvec_sfl_boozer_free(gvec_sfl_boozer *sf);

/* Get_Boozer_sinterp: X1, X2, LA are (nBase, modes) of the respective bases */
void gvec_sfl_boozer_get(gvec_sfl_boozer *sf, const gvec_base *X1_base, const gvec_base *X2_base,
                         const gvec_base *LA_base, const double *X1, const double *X2, const double *LA);

/* find_boozer_angles: tz_boozer (2, tz_dim) -> out (2, tz_dim, nrho) */
void gvec_find_boozer_angles(int nrho, const double *iota, const gvec_fbase *fbase, const double *LA_in,
                             const double *nu_in, int tz_dim, const double *tz_boozer, double *out);
void gvec_sfl_boozer_find_angles(const gvec_sfl_boozer *sf, int tz_dim, const double *tz_boozer, double *out);
/* irho is 1-based as in the Fortran; out (2, tz_dim) */
void gvec_sfl_boozer_find_angles_irho(const gvec_sfl_boozer *sf, int irho, int tz_dim, const double *tz_boozer,
                                      double *out);

/* evaluate_boozer_list_tz_all: qsel "LA" or "NU"; irho 0-based (the Fortran adds 1); out6 = Q, dQ_dthet, dQ_dzeta,
 * dQ_dtt, dQ_dtz, dQ_dzz, each (n_s, n_tz) */
void gvec_sfl_boozer_eval_tz_all(const gvec_sfl_boozer *sf, int n_s, int n_tz, const int *irho, const double *thetazeta,
                                 const char *qsel, double **out6);

/* init_boozer of pygvec: iota and phiPrime from the profiles of the state, nfp and hmap from the state */
gvec_sfl_boozer *gvec_st_init_boozer(const gvec_mhd3d *m, const int mn_max[2], const int mn_nyq[2], const char *sin_cos,
                                     int nrho, const double *rho_pos, int relambda);
/* get_boozer of pygvec: uses the bases and the solution of the state */
void gvec_st_get_boozer(const gvec_mhd3d *m, const gvec_solvar *U, gvec_sfl_boozer *sf);

#endif
