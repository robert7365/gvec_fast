#ifndef GVEC_HMAP_H
#define GVEC_HMAP_H
/* Coordinate map h: (q1,q2,zeta) -> (x,y,z), GVEC v1.5.1 (src/hmap/hmap.F90, hmap_axisNB.F90, hmap_frenet.F90,
 * hmap_RZ.F90).
 *   which_hmap = 21: axisNB, frame X0,N,B of a closed curve read from a "G-frame" netCDF file (production)
 *   which_hmap = 20: signed Frenet frame of a curve given by R,Z Fourier coefficients
 *   which_hmap = 1:  torus, X1 = R, X2 = Z, zeta = toroidal angle (x = R cos(zeta), y = -R sin(zeta), z = Z);
 *                    no parameters and no auxiliary data (the aux routines evaluate the pointwise ones at xv->zeta);
 *                    nfp = -1 (taken from the parameter file "nfp"), n_max = 0
 * Not ported: 3 (cylinder) and 10 (knot).
 * See docs/design_hmap.md. All 3-vectors are double[3]; arrays of points are Fortran column-major. */
#include "fbase.h"

typedef struct {
  double zeta;
  int do_2nd_der;
  /* id 21 */
  double X0[3], T[3], N[3], B[3], Np[3], Bp[3], Tp[3], Npp[3], Bpp[3], NxB[3], NpxB[3], NxBp[3];
  double NN, BB, NB, NpN, NpB, BpN, BpB;
  /* id 20 (X0, T, N, B shared with id 21) */
  double lp, kappa, tau, sigma, lp_p, kappa_p, tau_p;
  /* id 1: only zeta and do_2nd_der are used */
} gvec_hmap_aux;

typedef struct {
  int which_hmap;
  int nfp;    /* -1: not set by the map */
  int n_max;
  /* id 21 */
  char ncfile[1024];
  int nzeta, sgn_rot;
  double *zeta;                      /* (nzeta) */
  double *xyz, *Nxyz, *Bxyz;         /* (3, nfp*nzeta) */
  double *xyz_hat, *Nxyz_hat, *Bxyz_hat; /* (3, modes) */
  gvec_fbase fb_hat;
  /* id 20 */
  double *rc, *rs, *zc, *zs;         /* (0:n_max) */
  int *Xn;                           /* (0:n_max) = n*nfp */
  int omnig;
} gvec_hmap;

/* hmap_new: reads the hmap_* parameters (readin must be filled) and initialises the map */
void gvec_hmap_new(gvec_hmap *h, int which_hmap);
void gvec_hmap_free(gvec_hmap *h);
/* direct initialisation without the parameter file (for tests) */
void gvec_hmap_axisNB_init_params(gvec_hmap *h, const char *ncfile, int nvisu);
void gvec_hmap_frenet_init_params(gvec_hmap *h, int nfp, int n_max, int nvisu, const double *rc, const double *rs,
                                  const double *zc, const double *zs, int omnig);

void gvec_hmap_init_aux(const gvec_hmap *h, double zeta, int do_2nd_der, gvec_hmap_aux *xv);
/* hmap_new_auxvar: xv[nzeta] */
void gvec_hmap_new_auxvar(const gvec_hmap *h, int nzeta, const double *zeta, int do_2nd_der, gvec_hmap_aux *xv);

/* eval_all: all 24 arrays have ndims[0]*ndims[1]*ndims[2] values (index i + n0*(j + n1*k)); dim_zeta in 1..3
 * says which index selects xv. */
void gvec_hmap_eval_all(const gvec_hmap *h, const int ndims[3], int dim_zeta, const gvec_hmap_aux *xv,
                        const double *q1, const double *q2, const double *dX1_dt, const double *dX2_dt,
                        const double *dX1_dz, const double *dX2_dz,
                        double *Jh, double *g_tt, double *g_tz, double *g_zz,
                        double *Jh_dq1, double *g_tt_dq1, double *g_tz_dq1, double *g_zz_dq1,
                        double *Jh_dq2, double *g_tt_dq2, double *g_tz_dq2, double *g_zz_dq2,
                        double *g_t1, double *g_t2, double *g_z1, double *g_z2, double *Gh11, double *Gh22);

/* pointwise routines, q = (q1,q2,zeta) */
void gvec_hmap_eval(const gvec_hmap *h, const double q[3], double x[3]);
void gvec_hmap_eval_dxdq(const gvec_hmap *h, const double q[3], const double qv[3], double out[3]);
void gvec_hmap_get_dx_dqi(const gvec_hmap *h, const double q[3], double d1[3], double d2[3], double d3[3]);
void gvec_hmap_get_ddx_dqij(const gvec_hmap *h, const double q[3], double d11[3], double d12[3], double d13[3],
                            double d22[3], double d23[3], double d33[3]);
double gvec_hmap_eval_Jh(const gvec_hmap *h, const double q[3]);
double gvec_hmap_eval_Jh_dq(const gvec_hmap *h, const double q[3], const double qv[3]);
double gvec_hmap_eval_gij(const gvec_hmap *h, const double qL[3], const double qG[3], const double qR[3]);
double gvec_hmap_eval_gij_dq(const gvec_hmap *h, const double qL[3], const double qG[3], const double qR[3],
                             const double qv[3]);
/* with precomputed auxiliary variables at the zeta of xv */
void gvec_hmap_eval_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv, double x[3]);
void gvec_hmap_eval_dxdq_aux(const gvec_hmap *h, double q1, double q2, double q1v, double q2v, double q3v,
                             const gvec_hmap_aux *xv, double out[3]);
void gvec_hmap_get_dx_dqi_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv, double d1[3],
                              double d2[3], double d3[3]);
void gvec_hmap_get_ddx_dqij_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv, double d11[3],
                                double d12[3], double d13[3], double d22[3], double d23[3], double d33[3]);
double gvec_hmap_eval_Jh_aux(const gvec_hmap *h, double q1, double q2, const gvec_hmap_aux *xv);
double gvec_hmap_eval_Jh_dq_aux(const gvec_hmap *h, double q1, double q2, double q1v, double q2v, double q3v,
                                const gvec_hmap_aux *xv);
double gvec_hmap_eval_gij_aux(const gvec_hmap *h, double qL1, double qL2, double qL3, double q1, double q2, double qR1,
                              double qR2, double qR3, const gvec_hmap_aux *xv);
double gvec_hmap_eval_gij_dq_aux(const gvec_hmap *h, double qL1, double qL2, double qL3, double q1, double q2,
                                 double qR1, double qR2, double qR3, double q1v, double q2v, double q3v,
                                 const gvec_hmap_aux *xv);

/* id 21: curve and frame (and zeta derivatives) at zeta; Tp, Npp, Bpp may be NULL */
void gvec_hmap_axisNB_eval_TNB(const gvec_hmap *h, double zeta, double X0[3], double T[3], double N[3], double B[3],
                               double Np[3], double Bp[3], double *Tp, double *Npp, double *Bpp);
/* id 20: curve X0 and its zeta derivatives; X0p4 may be NULL */
void gvec_hmap_frenet_eval_X0(const gvec_hmap *h, double zeta, double X0[3], double X0p[3], double X0pp[3],
                              double X0ppp[3], double *X0p4);
double gvec_hmap_frenet_sigma(const gvec_hmap *h, double zeta);

#endif
