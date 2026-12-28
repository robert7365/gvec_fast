#ifndef GVEC_STATE_H
#define GVEC_STATE_H
/* State evaluation routines of pygvec (MODgvec_py_state, src/pygvec/state.F90, GVEC v1.5.1) on a solution U of the
 * MHD3D functional m, and the PEST angle search (find_pest_angles, src/transform_sfl/transform_sfl.F90).
 * All arrays are Fortran column-major with the shapes of the Fortran routines; vector outputs are (3, n).
 * var is "X1", "X2" or "LA" (CHARACTER(LEN=2)); sel_deriv_s is "s"/"ss", sel_deriv_f "t"/"tt"/"z"/"zz"/"tz", any
 * other value (for example "" or "r") selects no derivative, as in Fortran.
 * The Boozer transform (init_boozer, get_boozer, evaluate_boozer_list_tz_all) is not ported. */
#include "mhd3d.h"

int gvec_st_nfp(const gvec_mhd3d *m);
void gvec_st_get_integration_points_num(const gvec_mhd3d *m, const char *var, int *n_s, int *n_t, int *n_z);
void gvec_st_get_integration_points(const gvec_mhd3d *m, const char *var, double *s_GP, double *s_w, double *t_w,
                                    double *z_w);
int gvec_st_get_sgrid_nelems(const gvec_mhd3d *m);
void gvec_st_get_sgrid_positions(const gvec_mhd3d *m, double *s_pos);
int gvec_st_get_modes(const gvec_mhd3d *m, const char *var);
void gvec_st_get_mn_max(const gvec_mhd3d *m, const char *var, int *m_max, int *n_max);
int gvec_st_get_mn_IP(const gvec_mhd3d *m, const char *var);
int gvec_st_get_s_nbase(const gvec_mhd3d *m, const char *var);
void gvec_st_get_s_IP(const gvec_mhd3d *m, const char *var, double *s_IP);

/* result (n_s, n_tz) */
void gvec_st_evaluate_base_list_tz(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_tz, const double *s,
                                   const double *thetazeta, const char *var, const char *sel_deriv_s,
                                   const char *sel_deriv_f, double *result);
/* out[10] (n_s, n_tz): Q, dQ_ds, dQ_dthet, dQ_dzeta, dQ_dss, dQ_dst, dQ_dsz, dQ_dtt, dQ_dtz, dQ_dzz */
void gvec_st_evaluate_base_list_tz_all(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_tz, const double *s,
                                       const double *thetazeta, const char *var, double *const out[10]);
/* out[10] (n) */
void gvec_st_evaluate_base_list_stz_all(const gvec_mhd3d *m, const gvec_solvar *U, int n, const double *s,
                                        const double *thetazeta, const char *var, double *const out[10]);
/* result (n_s, n_t, n_z) */
void gvec_st_evaluate_base_tens(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_t, int n_z, const double *s,
                                const double *theta, const double *zeta, const char *var, const char *sel_deriv_s,
                                const char *sel_deriv_f, double *result);
void gvec_st_evaluate_base_tens_all(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, int n_t, int n_z,
                                    const double *s, const double *theta, const double *zeta, const char *var,
                                    double *const out[10]);

/* in[9]: X1, X2, zeta, dX1_ds, dX2_ds, dX1_dthet, dX2_dthet, dX1_dzeta, dX2_dzeta; out[4] (3,n): coord, e_s, e_thet, e_zeta.
 * pw: pointwise hmap routines instead of the auxiliary-variable ones (same results) */
void gvec_st_evaluate_hmap(const gvec_mhd3d *m, int n, const double *const in[9], double *const out[4], int pw);
/* in[3]: X1, X2, zeta; out[4] (3,n): pos, dx_dq1, dx_dq2, dx_dq3 */
void gvec_st_evaluate_hmap_only(const gvec_mhd3d *m, int n, const double *const in[3], double *const out[4], int pw);
/* in[3]: X1, X2, zeta; out[6] (3,n): k_11, k_12, k_13, k_22, k_23, k_33 */
void gvec_st_evaluate_hmap_derivs(const gvec_mhd3d *m, int n, const double *const in[3], double *const out[6]);
/* in[21]: X1, X2, zeta, dX1_ds, dX2_ds, dX1_dt, dX2_dt, dX1_dz, dX2_dz, dX1_dss, dX2_dss, dX1_dst, dX2_dst,
 *         dX1_dsz, dX2_dsz, dX1_dtt, dX2_dtt, dX1_dtz, dX2_dtz, dX1_dzz, dX2_dzz;
 * out[18]: dg_ss_ds, dg_st_ds, dg_sz_ds, dg_tt_ds, dg_tz_ds, dg_zz_ds, (same)_dt, (same)_dz */
void gvec_st_evaluate_metric_derivs(const gvec_mhd3d *m, int n, const double *const in[21], double *const out[18]);
/* in[9]: X1, X2, zeta, dX1_ds, dX2_ds, dX1_dt, dX2_dt, dX1_dz, dX2_dz; out[3]: dJh_ds, dJh_dt, dJh_dz */
void gvec_st_evaluate_jac_h_derivs(const gvec_mhd3d *m, int n, const double *const in[9], double *const out[3], int pw);
/* var: "iota", "p", "chi", "Phi" */
void gvec_st_evaluate_rho2_profile(const gvec_mhd3d *m, int n, const double *rho2, int deriv, const char *var,
                                   double *result);
void gvec_st_evaluate_profile(const gvec_mhd3d *m, int n, const double *rho, int deriv, const char *var,
                              double *result);
/* tz_pest (2, n_tz) -> tz_out (2, n_tz, n_s) */
void gvec_st_find_pest_angles_2d(const gvec_mhd3d *m, const gvec_solvar *U, int n_s, const double *s, int n_tz,
                                 const double *tz_pest, double *tz_out);

/* find_pest_angles (transform_sfl.F90): LA (modes, nrho), tz_pest (2, tz_dim) -> out (2, tz_dim, nrho) */
void gvec_find_pest_angles(int nrho, const gvec_fbase *fb, const double *LA, int tz_dim, const double *tz_pest,
                           double *out);

#endif
