/* libgvec_c.so entry points, see gvec_lib.h. GVEC aborts inside a call are caught with setjmp/longjmp through the
 * abort handler (the C counterpart of redirect_abort / f90wrap_abort): the call returns 1 and the message is kept.
 * Memory allocated by the aborted routine itself is not freed (the Fortran library leaks in the same case); the run
 * and state objects are freed by gvec_lib_run_cleanup / gvec_lib_state_finalize. */
#include "gvec_lib.h"
#include "gvec_run.h"
#include "gvec_state.h"
#include "gvec_util.h"
#include "sfl_boozer.h"
#include <setjmp.h>
#include <stdio.h>
#include <string.h>

static jmp_buf *cur_jmp = NULL;
static char lib_err[GVEC_MAXLEN];

static void on_abort(const char *msg) {
  snprintf(lib_err, sizeof lib_err, "%s", msg);
  if (cur_jmp) longjmp(*cur_jmp, 1);
}

static void flush_out(void) { fflush(gvec_out ? gvec_out : stdout); }

#define LIB_BEGIN                                    \
  jmp_buf jb_;                                       \
  jmp_buf *prev_ = cur_jmp;                          \
  gvec_set_abort_handler(on_abort);                  \
  if (setjmp(jb_)) {                                 \
    cur_jmp = prev_;                                 \
    flush_out();                                     \
    return 1;                                        \
  }                                                  \
  cur_jmp = &jb_;
#define LIB_END     \
  cur_jmp = prev_;  \
  flush_out();      \
  return 0;

const char *gvec_lib_error(void) { return lib_err; }
int gvec_lib_maxlen(void) { return GVEC_MAXLEN; }
const char *gvec_lib_version(void) { return "gvec_c (port of GVEC v1.5.1)"; }

/* ------------------------------------------------------------------------------------------------ binding */
int gvec_lib_redirect_stdout(const char *filename) {
  LIB_BEGIN
  if (gvec_out && gvec_out != stdout && gvec_out != stderr) fclose(gvec_out);
  gvec_out = fopen(filename, "a");
  if (!gvec_out) {
    gvec_out = stdout;
    GVEC_ABORT(NULL, "could not open file '%s' for stdout redirect.", filename);
  }
  LIB_END
}

int gvec_lib_flush_stdout(void) {
  LIB_BEGIN
  if (fflush(gvec_out ? gvec_out : stdout) != 0) GVEC_ABORT(NULL, "could not flush standard output");
  LIB_END
}

/* ------------------------------------------------------------------------------------------------ run */
int gvec_lib_run(const char *parameterfile, const char *restartfile) {
  LIB_BEGIN
  gvec_run(parameterfile, restartfile);
  LIB_END
}
int gvec_lib_run_initialized(void) { return gvec_run_active(); }
int gvec_lib_run_cleanup(void) {
  LIB_BEGIN
  gvec_run_cleanup();
  LIB_END
}

/* ------------------------------------------------------------------------------------------------ state */
int gvec_lib_state_init(const char *parameterfile) {
  LIB_BEGIN
  gvec_post_init(parameterfile);
  LIB_END
}
int gvec_lib_state_readstate(const char *statefile) {
  LIB_BEGIN
  gvec_post_readstate(statefile);
  LIB_END
}
int gvec_lib_state_initsolution(void) {
  LIB_BEGIN
  gvec_post_initsolution();
  LIB_END
}
int gvec_lib_state_finalize(void) {
  LIB_BEGIN
  gvec_post_finalize();
  LIB_END
}
int gvec_lib_state_initialized(void) { return gvec_post_initialized(); }
int gvec_lib_state_nfp(void) { return gvec_post_initialized() ? gvec_st_nfp(gvec_post_mhd3d()) : 0; }

#define M gvec_post_mhd3d()
#define U gvec_post_solution()

int gvec_lib_get_integration_points_num(const char *var, int *n_s, int *n_t, int *n_z) {
  LIB_BEGIN
  gvec_st_get_integration_points_num(M, var, n_s, n_t, n_z);
  LIB_END
}
int gvec_lib_get_integration_points(const char *var, double *s_GP, double *s_w, double *t_w, double *z_w) {
  LIB_BEGIN
  gvec_st_get_integration_points(M, var, s_GP, s_w, t_w, z_w);
  LIB_END
}
int gvec_lib_get_sgrid_nelems(int *nelems) {
  LIB_BEGIN
  *nelems = gvec_st_get_sgrid_nelems(M);
  LIB_END
}
int gvec_lib_get_sgrid_positions(double *s_pos) {
  LIB_BEGIN
  gvec_st_get_sgrid_positions(M, s_pos);
  LIB_END
}
int gvec_lib_get_modes(const char *var, int *modes) {
  LIB_BEGIN
  *modes = gvec_st_get_modes(M, var);
  LIB_END
}
int gvec_lib_get_mn_max(const char *var, int *m_max, int *n_max) {
  LIB_BEGIN
  gvec_st_get_mn_max(M, var, m_max, n_max);
  LIB_END
}
int gvec_lib_get_mn_ip(const char *var, int *mn_IP) {
  LIB_BEGIN
  *mn_IP = gvec_st_get_mn_IP(M, var);
  LIB_END
}
int gvec_lib_get_s_nbase(const char *var, int *nbase) {
  LIB_BEGIN
  *nbase = gvec_st_get_s_nbase(M, var);
  LIB_END
}
int gvec_lib_get_s_ip(const char *var, double *s_IP) {
  LIB_BEGIN
  gvec_st_get_s_IP(M, var, s_IP);
  LIB_END
}

int gvec_lib_evaluate_base_list_tz(int n_s, int n_tz, const double *s, const double *thetazeta, const char *var,
                                   const char *sel_deriv_s, const char *sel_deriv_f, double *result) {
  LIB_BEGIN
  gvec_st_evaluate_base_list_tz(M, U, n_s, n_tz, s, thetazeta, var, sel_deriv_s, sel_deriv_f, result);
  LIB_END
}
int gvec_lib_evaluate_base_list_tz_all(int n_s, int n_tz, const double *s, const double *thetazeta, const char *var,
                                       double **out10) {
  LIB_BEGIN
  gvec_st_evaluate_base_list_tz_all(M, U, n_s, n_tz, s, thetazeta, var, out10);
  LIB_END
}
int gvec_lib_evaluate_base_list_stz_all(int n, const double *s, const double *thetazeta, const char *var, double **out10) {
  LIB_BEGIN
  gvec_st_evaluate_base_list_stz_all(M, U, n, s, thetazeta, var, out10);
  LIB_END
}
int gvec_lib_evaluate_base_tens(int n_s, int n_t, int n_z, const double *s, const double *theta, const double *zeta,
                                const char *var, const char *sel_deriv_s, const char *sel_deriv_f, double *result) {
  LIB_BEGIN
  gvec_st_evaluate_base_tens(M, U, n_s, n_t, n_z, s, theta, zeta, var, sel_deriv_s, sel_deriv_f, result);
  LIB_END
}
int gvec_lib_evaluate_base_tens_all(int n_s, int n_t, int n_z, const double *s, const double *theta, const double *zeta,
                                    const char *var, double **out10) {
  LIB_BEGIN
  gvec_st_evaluate_base_tens_all(M, U, n_s, n_t, n_z, s, theta, zeta, var, out10);
  LIB_END
}
int gvec_lib_evaluate_hmap(int n, const double **in9, double **out4, int pw) {
  LIB_BEGIN
  gvec_st_evaluate_hmap(M, n, in9, out4, pw);
  LIB_END
}
int gvec_lib_evaluate_hmap_only(int n, const double **in3, double **out4, int pw) {
  LIB_BEGIN
  gvec_st_evaluate_hmap_only(M, n, in3, out4, pw);
  LIB_END
}
int gvec_lib_evaluate_hmap_derivs(int n, const double **in3, double **out6) {
  LIB_BEGIN
  gvec_st_evaluate_hmap_derivs(M, n, in3, out6);
  LIB_END
}
int gvec_lib_evaluate_metric_derivs(int n, const double **in21, double **out18) {
  LIB_BEGIN
  gvec_st_evaluate_metric_derivs(M, n, in21, out18);
  LIB_END
}
int gvec_lib_evaluate_jac_h_derivs(int n, const double **in9, double **out3, int pw) {
  LIB_BEGIN
  gvec_st_evaluate_jac_h_derivs(M, n, in9, out3, pw);
  LIB_END
}
int gvec_lib_evaluate_rho2_profile(int n, const double *rho2, int deriv, const char *var, double *result) {
  LIB_BEGIN
  gvec_st_evaluate_rho2_profile(M, n, rho2, deriv, var, result);
  LIB_END
}
int gvec_lib_evaluate_profile(int n, const double *rho, int deriv, const char *var, double *result) {
  LIB_BEGIN
  gvec_st_evaluate_profile(M, n, rho, deriv, var, result);
  LIB_END
}
int gvec_lib_find_pest_angles_2d(int n_s, const double *s, int n_tz, const double *tz_pest, double *tz_out) {
  LIB_BEGIN
  gvec_st_find_pest_angles_2d(M, U, n_s, s, n_tz, tz_pest, tz_out);
  LIB_END
}

/* ------------------------------------------------------------------------------------------------ Boozer transform */
/* The handle is a gvec_sfl_boozer*; several objects can exist at the same time (as in pygvec). They borrow the map of
 * the state: use them only while the state is initialised (pygvec drops them in State.unbind). */
int gvec_lib_boozer_init(const int *mn_max, const int *mn_nyq, const char *sin_cos, int nrho, const double *rho_pos,
                         int relambda, void **handle) {
  LIB_BEGIN
  *handle = gvec_st_init_boozer(M, mn_max, mn_nyq, sin_cos, nrho, rho_pos, relambda);
  LIB_END
}
int gvec_lib_boozer_get(void *h) {
  LIB_BEGIN
  gvec_st_get_boozer(M, U, (gvec_sfl_boozer *)h);
  LIB_END
}
int gvec_lib_boozer_free(void *h) {
  LIB_BEGIN
  gvec_sfl_boozer_free((gvec_sfl_boozer *)h);
  LIB_END
}
int gvec_lib_boozer_info(void *h, int *nrho, int *relambda, int *modes, int *initialized) {
  const gvec_sfl_boozer *sf = (const gvec_sfl_boozer *)h;
  *nrho = sf->nrho;
  *relambda = sf->relambda;
  *modes = sf->nu_fbase.modes;
  *initialized = sf->initialized;
  return 0;
}
int gvec_lib_boozer_dofs(void *h, double *lambda, double *nu) {
  const gvec_sfl_boozer *sf = (const gvec_sfl_boozer *)h;
  size_t n = (size_t)sf->nu_fbase.modes * (size_t)sf->nrho;
  memcpy(lambda, sf->lambda, sizeof(double) * n);
  memcpy(nu, sf->nu, sizeof(double) * n);
  return 0;
}
int gvec_lib_boozer_find_angles(void *h, int tz_dim, const double *tz_boozer, double *out) {
  LIB_BEGIN
  gvec_sfl_boozer_find_angles((const gvec_sfl_boozer *)h, tz_dim, tz_boozer, out);
  LIB_END
}
int gvec_lib_boozer_find_angles_irho(void *h, int irho, int tz_dim, const double *tz_boozer, double *out) {
  LIB_BEGIN
  gvec_sfl_boozer_find_angles_irho((const gvec_sfl_boozer *)h, irho, tz_dim, tz_boozer, out);
  LIB_END
}
int gvec_lib_boozer_eval_tz_all(void *h, int n_s, int n_tz, const int *irho, const double *thetazeta, const char *qsel,
                                double **out6) {
  LIB_BEGIN
  gvec_sfl_boozer_eval_tz_all((const gvec_sfl_boozer *)h, n_s, n_tz, irho, thetazeta, qsel, out6);
  LIB_END
}
