#ifndef GVEC_LIB_H
#define GVEC_LIB_H
/* Public C interface of libgvec_c.so: the entry points of the pygvec Fortran library (GVEC v1.5.1,
 * src/pygvec/{run,state,binding}.F90) for the Python backend (python/gvec_cbackend).
 *
 * Every function returns 0 on success. If GVEC aborts, the function returns 1 and gvec_lib_error() gives the message
 * in the Fortran layout "<subregions> | <ErrorType> | <message>", which gvec.errors.catch_gvec_errors maps to the
 * Python exception classes. Arrays are float64, Fortran (column-major) order, shapes as in state.F90.
 * One process-wide run and one process-wide state, as in the Fortran library. Not thread-safe. */

const char *gvec_lib_error(void);
int gvec_lib_maxlen(void);                              /* MODgvec_Globals MAXLEN */
const char *gvec_lib_version(void);

/* binding */
int gvec_lib_redirect_stdout(const char *filename);    /* append; replaces stdout for all further GVEC output */
int gvec_lib_flush_stdout(void);

/* run */
int gvec_lib_run(const char *parameterfile, const char *restartfile /* NULL: none */);
int gvec_lib_run_initialized(void);
int gvec_lib_run_cleanup(void);

/* state */
int gvec_lib_state_init(const char *parameterfile);
int gvec_lib_state_readstate(const char *statefile);
int gvec_lib_state_initsolution(void);
int gvec_lib_state_finalize(void);
int gvec_lib_state_initialized(void);
int gvec_lib_state_nfp(void);                           /* 0 if not initialised */
int gvec_lib_get_integration_points_num(const char *var, int *n_s, int *n_t, int *n_z);
int gvec_lib_get_integration_points(const char *var, double *s_GP, double *s_w, double *t_w, double *z_w);
int gvec_lib_get_sgrid_nelems(int *nelems);
int gvec_lib_get_sgrid_positions(double *s_pos);
int gvec_lib_get_modes(const char *var, int *modes);
int gvec_lib_get_mn_max(const char *var, int *m_max, int *n_max);
int gvec_lib_get_mn_ip(const char *var, int *mn_IP);
int gvec_lib_get_s_nbase(const char *var, int *nbase);
int gvec_lib_get_s_ip(const char *var, double *s_IP);
int gvec_lib_evaluate_base_list_tz(int n_s, int n_tz, const double *s, const double *thetazeta, const char *var,
                                   const char *sel_deriv_s, const char *sel_deriv_f, double *result);
int gvec_lib_evaluate_base_list_tz_all(int n_s, int n_tz, const double *s, const double *thetazeta, const char *var,
                                       double **out10);
int gvec_lib_evaluate_base_list_stz_all(int n, const double *s, const double *thetazeta, const char *var, double **out10);
int gvec_lib_evaluate_base_tens(int n_s, int n_t, int n_z, const double *s, const double *theta, const double *zeta,
                                const char *var, const char *sel_deriv_s, const char *sel_deriv_f, double *result);
int gvec_lib_evaluate_base_tens_all(int n_s, int n_t, int n_z, const double *s, const double *theta, const double *zeta,
                                    const char *var, double **out10);
int gvec_lib_evaluate_hmap(int n, const double **in9, double **out4, int pw);
int gvec_lib_evaluate_hmap_only(int n, const double **in3, double **out4, int pw);
int gvec_lib_evaluate_hmap_derivs(int n, const double **in3, double **out6);
int gvec_lib_evaluate_metric_derivs(int n, const double **in21, double **out18);
int gvec_lib_evaluate_jac_h_derivs(int n, const double **in9, double **out3, int pw);
int gvec_lib_evaluate_rho2_profile(int n, const double *rho2, int deriv, const char *var, double *result);
int gvec_lib_evaluate_profile(int n, const double *rho, int deriv, const char *var, double *result);
int gvec_lib_find_pest_angles_2d(int n_s, const double *s, int n_tz, const double *tz_pest, double *tz_out);

/* Boozer transform (init_boozer, get_boozer, find_angles, find_angles_irho, evaluate_boozer_list_tz_all). The handle is
 * an opaque pointer; objects borrow the map of the state, so free them before gvec_lib_state_finalize. mn_max, mn_nyq:
 * int[2]; sin_cos: Fortran string (" _sin_", " _cos_", "_sin_cos_"); lambda, nu in _dofs: (modes, nrho) each. */
int gvec_lib_boozer_init(const int *mn_max, const int *mn_nyq, const char *sin_cos, int nrho, const double *rho_pos,
                         int relambda, void **handle);
int gvec_lib_boozer_get(void *handle);
int gvec_lib_boozer_free(void *handle);
int gvec_lib_boozer_info(void *handle, int *nrho, int *relambda, int *modes, int *initialized);
int gvec_lib_boozer_dofs(void *handle, double *lambda, double *nu);
int gvec_lib_boozer_find_angles(void *handle, int tz_dim, const double *tz_boozer, double *out /* (2,tz_dim,nrho) */);
int gvec_lib_boozer_find_angles_irho(void *handle, int irho /* 1-based */, int tz_dim, const double *tz_boozer,
                                     double *out /* (2,tz_dim) */);
int gvec_lib_boozer_eval_tz_all(void *handle, int n_s, int n_tz, const int *irho /* 0-based */, const double *thetazeta,
                                const char *qsel /* "LA" or "NU" */, double **out6);

#endif
