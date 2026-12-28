/* Port of the GVEC v1.5.1 run sequence: rungvec (src/rungvec.F90), InitOutput, InitAnalyze (visualisation off),
 * InitRestart/RestartFromState/WriteState (src/restart, src/readstate), InitSolutionMHD3D (mhd3d.F90) and the
 * minimizer (src/functionals/mhd3d/mhd3d_minimize.F90: gradient descent 0, accelerated gradient descent 10). */
#include "gvec_run.h"
#include "csvlog.h"
#include "dump.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "lambda_solve.h"
#include "mhd3d.h"
#include "readin.h"
#include "statefile.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/time.h>

static const double PI_ = 3.14159265358979323846264338327950288;

typedef struct {
  gvec_mhd3d *m;
  char ProjectName[101];
  int outputLevel;
  int doRestart;
  char RestartFile[1024];
  int iAnalyze;
  /* minimizer */
  int MinType; /* 0 or 10 */
  int restart_iter, logger_is_initialized, JacCheck, iter, nStepDecreased, nSkip_Jac, nSkip_dW;
  int lastoutputIter, logiter_ramp, logscreen, outputIter, nlogScreen, logIter, DoCheckDistance, DoCheckAxis;
  double dt, deltaW, dW_allowed, t_pseudo, Fnorm[3], Fnorm0[3], Fnorm_old[3], W_MHD3D_0;
  double min_dt_out, max_dt_out, min_dW_out, max_dW_out, sum_dW_out;
  int StartTimeArray[8];
  gvec_solvar dofs[5];      /* dofs(-3:1) -> [k+3] */
  gvec_solvar force[2];     /* force(-1:0) -> [k+1] */
  gvec_solvar temp_dofs[3]; /* (-1:1) -> [k+1] */
  gvec_solvar velocity[3];  /* (-1:1) -> [k+1] */
  double Vnorm[3], tau[10], tau_bar;
  int ndamp;
  gvec_csvlog log;
} gvec_run_t;

#define DOFS(k) R->dofs[(k) + 3]
#define FORCE(k) R->force[(k) + 1]
#define TMP(k) R->temp_dofs[(k) + 1]
#define VEL(k) R->velocity[(k) + 1]

/* DATE_AND_TIME(values=): year, month, day, utc offset (min), hour, minute, second, millisecond */
static void date_and_time(int v[8]) {
  struct timeval tv;
  gettimeofday(&tv, NULL);
  struct tm lt;
  localtime_r(&tv.tv_sec, &lt);
  v[0] = lt.tm_year + 1900; v[1] = lt.tm_mon + 1; v[2] = lt.tm_mday; v[3] = (int)(lt.tm_gmtoff / 60);
  v[4] = lt.tm_hour; v[5] = lt.tm_min; v[6] = lt.tm_sec; v[7] = (int)(tv.tv_usec / 1000);
}
static void print_date(const char *prefix) {
  int t[8];
  date_and_time(t);
  fprintf(gvec_out, "%s%04d-%02d-%02d %02d:%02d:%02d\n", prefix, t[0], t[1], t[2], t[4], t[5], t[6]);
}

static char *E(char *b, int w, int d, double x) { return ffmt_E(b, w, d, x); }

/* ------------------------------------------------------------------------------------------------ state output */
static void write_state(gvec_run_t *R, const gvec_solvar *U, int fileID) {
  gvec_mhd3d *m = R->m;
  char fn[512];
  gvec_statefile_name(fn, sizeof fn, R->ProjectName, R->outputLevel, fileID);
  fprintf(gvec_out, "   WRITE SOLUTION VARIABLE TO FILE    \"%s\" ...", fn);
  double vol, surfAvg;
  gvec_mhd3d_eval_totals(m, U, &vol, &surfAvg);
  double a_minor = sqrt(surfAvg / PI_), r_major = vol / (2.0 * PI_ * surfAvg);
  fprintf(gvec_out, " ...");
  gvec_state_file st;
  memset(&st, 0, sizeof st);
  st.outputLevel = R->outputLevel;
  st.fileID = fileID;
  st.nElems = m->sgrid.nElems;
  st.grid_type = m->sgrid.grid_type;
  st.sp = m->X1_base.s.grid->sp;
  st.nfp = m->X1_base.f.nfp;
  st.degGP = m->X1_base.s.degGP;
  st.mn_nyq[0] = m->X1_base.f.mn_nyq[0];
  st.mn_nyq[1] = m->X1_base.f.mn_nyq[1];
  st.which_hmap = m->which_hmap;
  const gvec_base *bs[3] = {&m->X1_base, &m->X2_base, &m->LA_base};
  double *d[3] = {U->X1, U->X2, U->LA};
  for (int v = 0; v < 3; v++) {
    st.base[v].nbase = bs[v]->s.nBase;
    st.base[v].deg = bs[v]->s.deg;
    st.base[v].continuity = bs[v]->s.continuity;
    st.base[v].modes = bs[v]->f.modes;
    st.base[v].sin_cos = bs[v]->f.sin_cos;
    st.base[v].excl_mn_zero = bs[v]->f.exclude_mn_zero ? 1 : 0;
    st.mn[v] = bs[v]->f.Xmn;
    st.dofs[v] = d[v];
  }
  int nB = m->X1_base.s.nBase;
  st.profiles = gvec_malloc(sizeof(double) * 5 * (size_t)nB);
  for (int is = 0; is < nB; is++) {
    double s = m->X1_base.s.s_IP[is];
    st.profiles[5 * is] = s;
    st.profiles[5 * is + 1] = gvec_profile_eval_at_rho(&m->Phi_profile, s, 0);
    st.profiles[5 * is + 2] = gvec_profile_eval_at_rho(&m->chi_profile, s, 0);
    st.profiles[5 * is + 3] = gvec_profile_eval_at_rho(&m->iota_profile, s, 0);
    st.profiles[5 * is + 4] = gvec_profile_eval_at_rho(&m->pres_profile, s, 0);
  }
  st.a_minor = a_minor;
  st.r_major = r_major;
  st.volume = vol;
  gvec_statefile_write(fn, &st);
  free(st.profiles);
  fprintf(gvec_out, "...DONE.\n");
}

/* RestartFromState: read the state, rebuild its bases and change to the current bases */
static void restart_from_state(gvec_run_t *R, const char *fileString, gvec_solvar *U) {
  gvec_mhd3d *m = R->m;
  fprintf(gvec_out, "RESTARTING FROM FILE ...\n");
  gvec_enter_subregion("restart-from-state");
  fprintf(gvec_out, "   READ STATEFILE    \"%s\" ...\n", fileString);
  FILE *t = fopen(fileString, "r");
  if (!t) GVEC_ABORT("FileNotFoundError", "STATEFILE: %s DOES NOT EXIST!!", fileString);
  fclose(t);
  gvec_state_file st;
  gvec_statefile_read(fileString, &st);
  if (m->hmap.nfp != -1 && m->hmap.nfp != st.nfp)
    GVEC_ABORT(NULL, "nfp from restart file does not match to nfp of hmap");
  gvec_sgrid g_r;
  gvec_sgrid_init(&g_r, st.nElems, st.grid_type, st.sp);
  gvec_base b_r[3];
  const char *scm[3] = {"_sin_", "_cos_", "_sincos_"};
  for (int v = 0; v < 3; v++) {
    int mmax = 0, nmax = 0;
    for (int i = 0; i < st.base[v].modes; i++) {
      if (st.mn[v][2 * i] > mmax || i == 0) mmax = st.mn[v][2 * i];
      if (st.mn[v][2 * i + 1] > nmax || i == 0) nmax = st.mn[v][2 * i + 1];
    }
    int mn_max[2] = {mmax, nmax / st.nfp};
    gvec_base_init(&b_r[v], st.base[v].deg, st.base[v].continuity, &g_r, st.degGP, mn_max, st.mn_nyq, st.nfp,
                   scm[st.base[v].sin_cos - 1], st.base[v].excl_mn_zero == 1);
  }
  fprintf(gvec_out, "...DONE.\n");
  {
    char b[8];
    fprintf(gvec_out, " outputLevel of restartFile: %s\n", ffmt_Im(b, 4, 4, st.outputLevel));
  }
  R->outputLevel = st.outputLevel + 1;
  int sameGrid = (g_r.nElems == m->sgrid.nElems && g_r.grid_type == m->sgrid.grid_type);
  const gvec_base *bs[3] = {&m->X1_base, &m->X2_base, &m->LA_base};
  int same[3];
  for (int v = 0; v < 3; v++) same[v] = gvec_sbase_same(&bs[v]->s, &b_r[v].s) && gvec_fbase_same(&bs[v]->f, &b_r[v].f, NULL);
  if (!(same[0] && same[1] && same[2])) {
    fprintf(gvec_out, "    ... restart from other configuration: \n         sameGrid= %c, sameX1= %c, sameX2= %c, sameLA= %c\n",
            sameGrid ? 'T' : 'F', same[0] ? 'T' : 'F', same[1] ? 'T' : 'F', same[2] ? 'T' : 'F');
  } else {
    fprintf(gvec_out, "     ... restart from same configuration ... \n");
  }
  double *d[3] = {U->X1, U->X2, U->LA};
  for (int v = 0; v < 3; v++) gvec_base_change_base(bs[v], &b_r[v], st.dofs[v], d[v]);
  for (int v = 0; v < 3; v++) gvec_base_free(&b_r[v]);
  gvec_sgrid_free(&g_r);
  gvec_statefile_free(&st);
  gvec_exit_subregion("restart-from-state");
  fprintf(gvec_out, "...DONE.\n");
}

/* CheckPos(U, spos, n_zeta, Pos(2,n_zeta)) */
static void check_pos(gvec_mhd3d *m, const gvec_solvar *U, double spos, int n_zeta, double *Pos) {
  int m1 = m->X1_base.f.modes, m2 = m->X2_base.f.modes;
  double *u1 = gvec_malloc(sizeof(double) * (size_t)m1), *u2 = gvec_malloc(sizeof(double) * (size_t)m2);
  gvec_sbase_evalDOF2D_s(&m->X1_base.s, spos, m1, 0, U->X1, u1);
  gvec_sbase_evalDOF2D_s(&m->X2_base.s, spos, m2, 0, U->X2, u2);
  for (int i = 1; i <= n_zeta; i++) {
    double zeta = 2.0 * PI_ * (double)(i - 1) / (double)(n_zeta * m->X1_base.f.nfp);
    double x[2] = {0.0, zeta};
    Pos[2 * (i - 1)] = gvec_fbase_evalDOF_x(&m->X1_base.f, x, 0, u1);
    Pos[2 * (i - 1) + 1] = gvec_fbase_evalDOF_x(&m->X2_base.f, x, 0, u2);
  }
  free(u1); free(u2);
}

static void analyze(gvec_run_t *R, int fileID) {
  R->iAnalyze++;
  (void)fileID; /* visualisation output is switched off (visu1D/2D/3D <= 0, checked in InitAnalyze) */
}

/* ------------------------------------------------------------------------------------------------ minimizer */
static void norms(const gvec_solvar *F, double out[3]) {
  double n2[3];
  gvec_solvar_norm_2(F, n2);
  for (int k = 0; k < 3; k++) out[k] = sqrt(n2[k]);
}

static void minimizer_new(gvec_run_t *R, const int varsize[6]) {
  gvec_mhd3d *m = R->m;
  R->MinType = m->MinimizerType;
  if (R->MinType != 0 && R->MinType != 10) {
    long ii = R->MinType;
    gvec_abort_at(__FILE__, __LINE__, "InvalidParameterError", &ii, NULL, "requested MinimizeType does not exist, expecting 0 or 10");
  }
  R->dt = m->start_dt;
  R->dW_allowed = m->dW_allowed;
  for (int k = 0; k < 5; k++) gvec_solvar_init(&R->dofs[k], varsize);
  for (int k = 0; k < 2; k++) gvec_solvar_init(&R->force[k], varsize);
  for (int k = 0; k < 3; k++) gvec_solvar_init(&R->temp_dofs[k], varsize);
  if (R->MinType == 10) {
    for (int k = 0; k < 3; k++) gvec_solvar_init(&R->velocity[k], varsize);
    R->tau_bar = 0.075;
    R->ndamp = 10;
    for (int k = 0; k < 10; k++) R->tau[k] = 0.0;
    R->Vnorm[0] = R->Vnorm[1] = R->Vnorm[2] = 0.0;
  }
  R->JacCheck = 1;
  R->nStepDecreased = 0; R->nSkip_Jac = 0; R->t_pseudo = 0.0; R->lastoutputIter = 0; R->iter = 0;
  R->logiter_ramp = 1; R->logscreen = 1; R->nSkip_dW = 0;
  R->restart_iter = 1;
  R->logger_is_initialized = 0;
  R->DoCheckDistance = m->DoCheckDistance;
  R->DoCheckAxis = m->DoCheckAxis;
  if (R->DoCheckDistance) GVEC_ABORT("NotImplementedError", "doCheckDistance=T is not ported yet");
  R->outputIter = m->outputIter;
  R->nlogScreen = m->nlogScreen;
  R->logIter = m->logIter;
  for (int k = 0; k < 3; k++) { R->Fnorm[k] = 10.0; R->Fnorm0[k] = 10.0; }
  R->W_MHD3D_0 = 0.0;
  R->deltaW = 0.0;
}

static void minimizer_reset(gvec_run_t *R) {
  gvec_mhd3d *m = R->m;
  R->JacCheck = 1;
  gvec_mhd3d_eval_aux(m, &DOFS(0), &R->JacCheck);
  DOFS(0).W_MHD3D = gvec_mhd3d_eval_energy(m, &DOFS(0), 0, &R->JacCheck);
  R->W_MHD3D_0 = DOFS(0).W_MHD3D;
  gvec_mhd3d_eval_force(m, &DOFS(0), 0, &R->JacCheck, &FORCE(0));
  norms(&FORCE(0), R->Fnorm0);
  for (int k = 0; k < 3; k++) { R->Fnorm[k] = R->Fnorm0[k]; R->Fnorm_old[k] = 1.1 * R->Fnorm0[k]; }
  gvec_solvar_set(&DOFS(-1), &DOFS(0));
  gvec_solvar_set(&DOFS(-2), &DOFS(0));
  if (R->MinType == 10) {
    gvec_solvar_set_scalar(&VEL(-1), 0.0);
    gvec_solvar_set_scalar(&VEL(0), 0.0);
    for (int k = 0; k < R->ndamp; k++) R->tau[k] = 0.15 / R->dt;
    R->tau_bar = 0.075;
  }
  R->min_dt_out = 1.0e+30; R->max_dt_out = 0.0; R->min_dW_out = 1.0e+30; R->max_dW_out = -1.0e+30; R->sum_dW_out = 0.0;
  R->nSkip_dW = 0;
  if (R->restart_iter) R->restart_iter = 0;
}

static void start_logging(gvec_run_t *R) {
  char a[32], b[32], c[32];
  double W = DOFS(0).W_MHD3D;
  int t[8];
  date_and_time(t);
  fprintf(gvec_out, "%%%%%%%%%%  START ITERATION, dt= %s  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n", E(a, 11, 4, R->dt));
  fprintf(gvec_out, "%%%% Sys date : %04d-%02d-%02d %02d:%02d:%02d\n", t[0], t[1], t[2], t[4], t[5], t[6]);
  fprintf(gvec_out, "%%%% dU = |Force|= %s%s%s\n", E(a, 21, 14, R->Fnorm[0]), E(b, 21, 14, R->Fnorm[1]), E(c, 21, 14, R->Fnorm[2]));
  if (R->MinType == 10) {
    char d[32];
    fprintf(gvec_out, "%%%% accel.GD: tau= %s |vel|= %s%s%s\n", E(d, 11, 4, R->tau_bar), E(a, 11, 4, R->Vnorm[0]),
            E(b, 11, 4, R->Vnorm[1]), E(c, 11, 4, R->Vnorm[2]));
  }
  for (int k = 0; k < 40; k++) fputs(" -", gvec_out);
  fputc('\n', gvec_out);
  memcpy(R->StartTimeArray, t, sizeof t);
  char fn[512];
  gvec_csvlog_name(fn, sizeof fn, R->ProjectName, R->outputLevel);
  gvec_csvlog_open(&R->log, fn, R->MinType == 10, R->DoCheckDistance, R->DoCheckAxis);
  double L[25];
  int n = 0;
  double first[11] = {0.0, 0.0, R->dt, R->dt, W, 0.0, 0.0, 0.0, R->Fnorm[0], R->Fnorm[1], R->Fnorm[2]};
  for (int k = 0; k < 11; k++) L[n++] = first[k];
  if (R->MinType == 10) { L[n++] = R->tau_bar; for (int k = 0; k < 3; k++) L[n++] = R->Vnorm[k]; }
  if (R->DoCheckDistance) { L[n++] = 0.0; L[n++] = 0.0; }
  if (R->DoCheckAxis) {
    double Pos[4];
    check_pos(R->m, &DOFS(0), 0.0, 2, Pos);
    for (int k = 0; k < 4; k++) L[n++] = Pos[k];
  }
  gvec_csvlog_row(&R->log, L, n);
  R->logger_is_initialized = 1;
}

static void logging(gvec_run_t *R, int quiet) {
  char a[32], b[32], c[32], d[32];
  int t[8];
  date_and_time(t);
  double W = DOFS(0).W_MHD3D;
  if (!quiet) {
    for (int k = 0; k < 80; k++) fputc('%', gvec_out);
    fputc('\n', gvec_out);
    fprintf(gvec_out, "%%%% Sys date : %04d-%02d-%02d %02d:%02d:%02d\n", t[0], t[1], t[2], t[4], t[5], t[6]);
    char i8[16], j8[16], k8[16];
    fprintf(gvec_out, "%%%% #ITERATIONS= %s, #skippedIter (Jac/dW)= %s%s\n", ffmt_I(i8, 8, R->iter), ffmt_I(j8, 8, R->nSkip_Jac),
            ffmt_I(k8, 8, R->nSkip_dW));
    fprintf(gvec_out, "%%%% t_pseudo= %s, min/max dt= %s%s\n", E(a, 11, 4, R->t_pseudo), E(b, 11, 4, R->min_dt_out),
            E(c, 11, 4, R->max_dt_out));
    fprintf(gvec_out, "%%%% W_MHD3D= %s, min/max/sum deltaW= %s%s%s\n", E(a, 21, 14, W), E(b, 12, 4, R->min_dW_out),
            E(c, 12, 4, R->max_dW_out), E(d, 12, 4, R->sum_dW_out));
    fprintf(gvec_out, "%%%% dU = |Force|= %s%s%s\n", E(a, 21, 14, R->Fnorm[0]), E(b, 21, 14, R->Fnorm[1]), E(c, 21, 14, R->Fnorm[2]));
  }
  int runtime_ms = (t[4] - R->StartTimeArray[4]) * 360000 + (t[5] - R->StartTimeArray[5]) * 6000 +
                   (t[6] - R->StartTimeArray[6]) * 100 + (t[7] - R->StartTimeArray[7]);
  if (runtime_ms < 0) runtime_ms = 0;
  double L[25];
  int n = 0;
  double first[11] = {(double)R->iter, (double)runtime_ms / 100.0, R->min_dt_out, R->max_dt_out, W, R->min_dW_out,
                      R->max_dW_out, R->sum_dW_out, R->Fnorm[0], R->Fnorm[1], R->Fnorm[2]};
  for (int k = 0; k < 11; k++) L[n++] = first[k];
  if (R->MinType == 10) {
    if (!quiet)
      fprintf(gvec_out, "%%%% accel.GD: tau= %s |vel|= %s%s%s\n", E(d, 11, 4, R->tau_bar), E(a, 11, 4, R->Vnorm[0]),
              E(b, 11, 4, R->Vnorm[1]), E(c, 11, 4, R->Vnorm[2]));
    L[n++] = R->tau_bar;
    for (int k = 0; k < 3; k++) L[n++] = R->Vnorm[k];
  }
  if (R->DoCheckAxis) {
    double Pos[4];
    check_pos(R->m, &DOFS(0), 0.0, 2, Pos);
    if (!quiet) {
      char p1[32], p2[32], p3[32], p4[32];
      fprintf(gvec_out, "%%%% axis position (X1,X2,zeta=0     ): %s%s\n%%%% axis position (X1,X2,zeta=pi/nfp): %s%s\n",
              E(p1, 22, 14, Pos[0]), E(p2, 22, 14, Pos[1]), E(p3, 22, 14, Pos[2]), E(p4, 22, 14, Pos[3]));
    }
    for (int k = 0; k < 4; k++) L[n++] = Pos[k];
  }
  if (!quiet) {
    for (int k = 0; k < 40; k++) fputs(" -", gvec_out);
    fputc('\n', gvec_out);
  }
  gvec_csvlog_row(&R->log, L, n);
}

static void output_step(gvec_run_t *R, int fileID) {
  analyze(R, fileID);
  write_state(R, &DOFS(0), fileID);
}

static void minimize(gvec_run_t *R, double abstol, int maxIter_in) {
  gvec_mhd3d *m = R->m;
  int maxIter = R->iter + maxIter_in;
  while (R->iter < maxIter) {
    gvec_dump_set_iter(R->iter);
    if (R->restart_iter) minimizer_reset(R);
    if (!R->logger_is_initialized) start_logging(R);
    if (R->MinType == 0) {
      gvec_solvar_axby(&TMP(1), 1.0, &DOFS(0), R->dt, &FORCE(0));
    } else {
      for (int k = 0; k < R->ndamp - 1; k++) R->tau[k] = R->tau[k + 1];
      /* SUM(Fnorm**2): fused chain from 0 (disassembly of mhd3d_minimize.F90.o) */
      const double *F = R->Fnorm, *Fo = R->Fnorm_old;
      double sf = fma(F[2], F[2], fma(F[1], F[1], fma(F[0], F[0], 0.0)));
      double so = fma(Fo[2], Fo[2], fma(Fo[1], Fo[1], fma(Fo[0], Fo[0], 0.0)));
      R->tau[R->ndamp - 1] = fmin(0.15, fabs(log(sf / so))) / R->dt;
      double st = 0.0;
      for (int k = 0; k < R->ndamp; k++) st = st + R->tau[k];
      R->tau_bar = 0.5 * R->dt * st / (double)R->ndamp;
      gvec_solvar_axby(&VEL(1), ((1.0 - R->tau_bar) / (1.0 + R->tau_bar)), &VEL(0), (R->dt / (1.0 + R->tau_bar)), &FORCE(0));
      gvec_solvar_axby(&TMP(1), 1.0, &DOFS(0), R->dt, &VEL(1));
      norms(&VEL(1), R->Vnorm);
    }
    R->JacCheck = 2;
    TMP(1).W_MHD3D = gvec_mhd3d_eval_energy(m, &TMP(1), 1, &R->JacCheck);
    if (R->JacCheck <= -1) {
      R->nStepDecreased++;
      if (R->iter > 100) {
        write_state(R, &DOFS(0), R->iter);
        GVEC_ABORT("RuntimeError", "detJ<0. This is an abort during minimization (iteration count>100), where detJ<0 occurred.");
      }
      if (R->nStepDecreased > 130) {
        write_state(R, &DOFS(0), R->iter);
        double r = R->dt;
        gvec_abort_at(__FILE__, __LINE__, "InitializationError", NULL, &r, "detJ<0. This is an abort, since the timestep has been decreased by a factor of 1e-6 which still produces detJ<0.");
      }
      R->dt = 0.9 * R->dt;
      R->nSkip_Jac++;
      R->restart_iter = 1;
      gvec_solvar_set(&DOFS(0), &DOFS(-3));
      gvec_dump_i0("iter_reject", 1);
      char a[16], b[16];
      fprintf(gvec_out, "        %s...detJac<0, iter<=100, decrease stepsize to dt=%s and RESTART simulation!!!!!!!\n",
              ffmt_I(a, 8, R->iter), E(b, 11, 4, R->dt));
    } else {
      R->deltaW = TMP(1).W_MHD3D - DOFS(0).W_MHD3D;
      if (R->deltaW <= R->dW_allowed * R->W_MHD3D_0) {
        if (R->Fnorm[0] <= abstol && R->Fnorm[1] <= abstol && R->Fnorm[2] <= abstol) {
          logging(R, 0);
          fprintf(gvec_out, "    ==>Iteration finished, |force| in relative tolerance\n");
          break;
        }
        R->iter++;
        R->t_pseudo = R->t_pseudo + R->dt;
        gvec_solvar_set(&DOFS(-1), &DOFS(0));
        gvec_solvar_set(&DOFS(0), &TMP(1));
        if (R->MinType == 10) {
          gvec_solvar_set(&VEL(-1), &VEL(0));
          gvec_solvar_set(&VEL(0), &VEL(1));
        }
        gvec_mhd3d_eval_force(m, &TMP(1), 0, &R->JacCheck, &FORCE(0));
        for (int k = 0; k < 3; k++) R->Fnorm_old[k] = R->Fnorm[k];
        norms(&FORCE(0), R->Fnorm);
        R->nStepDecreased = 0;
        R->min_dt_out = fmin(R->min_dt_out, R->dt);
        R->max_dt_out = fmax(R->max_dt_out, R->dt);
        R->min_dW_out = fmin(R->min_dW_out, R->deltaW);
        R->max_dW_out = fmax(R->max_dW_out, R->deltaW);
        R->sum_dW_out = R->sum_dW_out + R->deltaW;
        if (gvec_dump_on()) {
          gvec_dump_r2("iter_X1", DOFS(0).X1, m->X1_base.s.nBase, m->X1_base.f.modes);
          gvec_dump_r2("iter_X2", DOFS(0).X2, m->X2_base.s.nBase, m->X2_base.f.modes);
          gvec_dump_r2("iter_LA", DOFS(0).LA, m->LA_base.s.nBase, m->LA_base.f.modes);
          double sc[7] = {R->dt, R->MinType == 10 ? R->tau_bar : 0.0, DOFS(0).W_MHD3D, R->Fnorm[0], R->Fnorm[1], R->Fnorm[2], R->deltaW};
          gvec_dump_r1("iter_scalars", sc, 7);
        }
        if (R->iter % R->logiter_ramp == 0) {
          logging(R, !((R->logiter_ramp >= R->logIter) && (R->logscreen % R->nlogScreen == 0)));
          if (!(R->logiter_ramp < R->logIter)) {
            R->logscreen++;
            R->min_dt_out = 1.0e+30; R->max_dt_out = 0.0; R->min_dW_out = 1.0e+30; R->max_dW_out = -1.0e+30;
            R->sum_dW_out = 0.0; R->nSkip_dW = 0;
          }
          R->logiter_ramp = R->logiter_ramp * 2 < R->logIter ? R->logiter_ramp * 2 : R->logIter;
        }
      } else {
        R->dt = 0.9 * R->dt;
        R->nStepDecreased++;
        R->nSkip_dW++;
        R->restart_iter = 1;
        gvec_dump_i0("iter_reject", 2);
        char a[16], b[16], c[16], d[16];
        fprintf(gvec_out, "        %s...deltaW=%s>%s*W_MHD3D_0, skip step and decrease stepsize to dt=%s\n", ffmt_I(a, 8, R->iter),
                E(b, 8, 2, R->deltaW), E(c, 8, 1, R->dW_allowed), E(d, 11, 4, R->dt));
        if (R->nStepDecreased > 130) {
          char e[32];
          fprintf(gvec_out, "Iteration stopped since no decent direction found with decreased timestep: %s\n", E(e, 21, 11, R->dt));
          gvec_print_sep();
          return;
        }
      }
    }
    if ((R->iter % R->outputIter == 0) && (R->lastoutputIter != R->iter)) {
      fprintf(gvec_out, "##########################  OUTPUT ##################################\n");
      output_step(R, R->iter);
      fprintf(gvec_out, "#####################################################################\n");
      R->lastoutputIter = R->iter;
    }
  }
  if (R->iter >= maxIter) fprintf(gvec_out, "maximum iteration count exceeded\n");
  fprintf(gvec_out, "... DONE.\n");
  gvec_print_sep();
  if (R->lastoutputIter != R->iter) output_step(R, R->iter < maxIter ? R->iter : maxIter);
}

/* ------------------------------------------------------------------------------------------------ init */
/* post: called from the pygvec state interface, which never calls Analyze, so visualisation settings are only read */
static void init_analyze(int post) {
  fprintf(gvec_out, "INIT ANALYZE ...\n");
  int m1 = -1, one = 1;
  int v1 = readin_getint("visu1D", &m1, 0), v2 = readin_getint("visu2D", &m1, 0), v3 = readin_getint("visu3D", &m1, 0);
  readin_getint("outfileType", &one, 0);
  double vmin[3] = {0.0, 0.0, 0.0}, vmax[3] = {1.0, 1.0, 1.0}, o[3];
  readin_getrealarray("visu_min", 3, vmin, 3, 0, o);
  readin_getrealarray("visu_max", 3, vmax, 3, 0, o);
  if (!post && (v1 > 0 || v2 > 0 || v3 > 0))
    GVEC_ABORT("NotImplementedError", "visualisation output (visu1D/visu2D/visu3D > 0) is not ported");
  int sfl = readin_getint("SFLout", &m1, 0);
  if (!post && sfl > -1) GVEC_ABORT("NotImplementedError", "SFLout > -1 (straight-field-line output) is not ported");
  fprintf(gvec_out, "... DONE\n");
  gvec_print_sep();
}

/* InitOutput */
static void init_output(gvec_run_t *R) {
  fprintf(gvec_out, "INIT OUTPUT ...\n");
  char *s = readin_getstr("ProjectName", "GVEC");
  snprintf(R->ProjectName, sizeof R->ProjectName, "%.100s", s);
  for (int n = (int)strlen(R->ProjectName); n > 0 && R->ProjectName[n - 1] == ' '; n--) R->ProjectName[n - 1] = '\0';
  free(s);
  R->outputLevel = 0;
  fprintf(gvec_out, "... DONE\n");
  gvec_print_sep();
}

/* functional%init: InitMHD3D including the minimizer and InitializeMHD3D_EvalFunc */
static void functional_init(gvec_run_t *R) {
  gvec_mhd3d *m = R->m;
  gvec_mhd3d_init(m);
  gvec_enter_subregion("initialize minimizer");
  int vs[6] = {m->X1_base.s.nBase, m->X2_base.s.nBase, m->LA_base.s.nBase, m->X1_base.f.modes, m->X2_base.f.modes,
               m->LA_base.f.modes};
  minimizer_new(R, vs);
  gvec_exit_subregion("initialize minimizer");
  gvec_mhd3d_evalfunc_init(m);
  gvec_exit_subregion("init-MHD3D");
  fprintf(gvec_out, "...DONE\n");
  gvec_print_sep();
}

static gvec_run_t *run_new(void) {
  gvec_run_t *R = gvec_calloc(1, sizeof *R);
  R->m = gvec_calloc(1, sizeof *R->m);
  return R;
}

/* frees everything of R; safe on a partly initialised R (all fields start zeroed) */
static void run_free(gvec_run_t *R) {
  if (!R) return;
  gvec_csvlog_close(&R->log);
  for (int k = 0; k < 5; k++) gvec_solvar_free(&R->dofs[k]);
  for (int k = 0; k < 2; k++) gvec_solvar_free(&R->force[k]);
  for (int k = 0; k < 3; k++) { gvec_solvar_free(&R->temp_dofs[k]); gvec_solvar_free(&R->velocity[k]); }
  if (R->m) gvec_mhd3d_free(R->m);
  free(R->m);
  free(R);
}

/* the run in progress (rungvec) and the pygvec post-processing state; process-wide like the Fortran module data */
static gvec_run_t *g_run = NULL;
static gvec_run_t *g_post = NULL;
static int g_post_initialized = 0;

static void init_solution(gvec_run_t *R) {
  gvec_mhd3d *m = R->m;
  fprintf(gvec_out, "    INITIALIZE SOLUTION...\n                           ...\n");
  gvec_enter_subregion("init-solution");
  if (R->doRestart) {
    fprintf(gvec_out, "    ... restarting from file ... \n");
    restart_from_state(R, R->RestartFile, &DOFS(0));
    gvec_mhd3d_init_solution(m, &DOFS(0), -1);
  } else {
    gvec_mhd3d_init_solution(m, &DOFS(0), m->which_init);
  }
  if (m->boundary_perturb) gvec_mhd3d_add_boundary_perturbation(m, &DOFS(0));
  gvec_exit_subregion("init-solution");
  if (m->init_LA) gvec_mhd3d_init_LA_from_solution(m, &DOFS(0));
  gvec_solvar_set(&DOFS(-1), &DOFS(0));
  gvec_solvar_set(&DOFS(-2), &DOFS(0));
  gvec_solvar_set(&DOFS(-3), &DOFS(0));
  if (gvec_dump_on()) {
    gvec_dump_r2("init_X1", DOFS(0).X1, m->X1_base.s.nBase, m->X1_base.f.modes);
    gvec_dump_r2("init_X2", DOFS(0).X2, m->X2_base.s.nBase, m->X2_base.f.modes);
    gvec_dump_r2("init_LA", DOFS(0).LA, m->LA_base.s.nBase, m->LA_base.f.modes);
    gvec_dump_r1("init_X1_b", m->X1_b, m->X1_base.f.modes);
    gvec_dump_r1("init_X2_b", m->X2_b, m->X2_base.f.modes);
    gvec_dump_r1("init_X1_a", m->X1_a, m->X1_base.f.modes);
    gvec_dump_r1("init_X2_a", m->X2_a, m->X2_base.f.modes);
  }
  int JacCheck = 2;
  gvec_mhd3d_init_profiles_GP(m);
  gvec_enter_subregion("check-solution");
  DOFS(0).W_MHD3D = gvec_mhd3d_eval_energy(m, &DOFS(0), 1, &JacCheck);
  if (JacCheck <= -1) {
    analyze(R, 0);
    if (JacCheck == -1) GVEC_ABORT("InitializationError", "JACOBIAN WITH SIGN CHANGE FOUND AFTER INITIALIZATION!");
    if (JacCheck == -2) GVEC_ABORT("InitializationError", "RELATIVE JACOBIAN TOO SMALL AFTER INITIALIZATION!");
    GVEC_ABORT("InitializationError", "ALL JACOBIANS NEGATIVE AFTER INITIALIZATION! (LEFT-HANDED COORDINATES)");
  }
  write_state(R, &DOFS(0), 0);
  gvec_mhd3d_eval_force(m, &DOFS(0), 0, &JacCheck, &FORCE(0));
  double fn[3];
  norms(&FORCE(0), fn);
  char a[16], b[16], c[16];
  fprintf(gvec_out, "        |Force|= %s%s%s\n", E(a, 11, 4, fn[0]), E(b, 11, 4, fn[1]), E(c, 11, 4, fn[2]));
  analyze(R, 0);
  gvec_exit_subregion("check-solution");
  fprintf(gvec_out, "    ...DONE\n");
  gvec_print_sep();
}

static const char *logo[18] = {
  "  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - ",
  " - - - - - - - - - - - - GGGGGGGGGGGGGGG - VVVVVVVV  - - - -  VVVVVVVV - EEEEEEEEEEEEEEEEEEEEEE  - - - - CCCCCCCCCCCCCCC - -  ",
  "  - - - - - - - - - - GGGG::::::::::::G - V::::::V  - - - -  V::::::V - E::::::::::::::::::::E  - - - CCCC::::::::::::C - - - ",
  " - - - - - - - - - GGG:::::::::::::::G - V::::::V  - - - -  V::::::V - E::::::::::::::::::::E  - - CCC:::::::::::::::C - - -  ",
  "  - - - - - - -  GG:::::GGGGGGGG::::G - V::::::V  - - - -  V::::::V - EEE:::::EEEEEEEEE::::E  -  CC:::::CCCCCCCC::::C - - - - ",
  " - - - - - - - GG:::::GG  - - GGGGGG -  V:::::V  - - - -  V:::::V  - - E:::::E - - - EEEEEE  - CC:::::CC - -  CCCCCC - - - -  ",
  "  - - - - - - G:::::GG  - - - - - - - - V:::::V - - - - V:::::V - - - E:::::E - - - - - - - - C:::::CC  - - - - - - - - - - - ",
  " - - - - - - G:::::G - - - - - - - - -  V:::::V  - -  V:::::V  - - - E:::::EEEEEEEEEEE - - - C:::::C - - - - - - - - - - - -  ",
  "  - - - - - G:::::G -  GGGGGGGGGG - - - V:::::V - - V:::::V - - - - E:::::::::::::::E - - - C:::::C - - - - - - - - - - - - - ",
  " - - - - - G:::::G -  G::::::::G - - -  V:::::V   V:::::V  - - - - E:::::::::::::::E - - - C:::::C - - - - - - - - - - - - -  ",
  "  - - - - G:::::G -  GGGGG::::G - - - - V:::::V V:::::V - - - - - E:::::EEEEEEEEEEE - - - C:::::C - - - - - - - - - - - - - - ",
  " - - - - G:::::G - - -  G::::G - - - -  V:::::V:::::V  - - - - - E:::::E - - - - - - - - C:::::C - - - - - - - - - - - - - -  ",
  "  - - -  G:::::G  - -  G::::G - - - - - V:::::::::V - - - - - - E:::::E - - - EEEEEE  -  C:::::C  - -  CCCCCC - - - - - - - - ",
  " - - - - G::::::GGGGGGG::::G - - - - -  V:::::::V  - - - - - EEE:::::EEEEEEEEE::::E  - - C::::::CCCCCCC::::C - - - - - - - -  ",
  "  - - - - G:::::::::::::::G - - - - - - V:::::V - - - - - - E::::::::::::::::::::E  - - - C:::::::::::::::C - - - - - - - - - ",
  " - - - - - GG::::GGGG::::G - - - - - -  V:::V  - - - - - - E::::::::::::::::::::E  - - - - CC::::::::::::C - - - - - - - - -  ",
  "  - - - - -  GGGG  GGGGGG - - - - - - - VVV - - - - - - - EEEEEEEEEEEEEEEEEEEEEE  - - - - -  CCCCCCCCCCCC - - - - - - - - - - ",
  " - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -  "};

int gvec_run(const char *parameterFile, const char *restartFile) {
  if (g_run) gvec_run_cleanup(); /* left over from an aborted run */
  gvec_run_t *R = run_new();
  gvec_mhd3d *m = R->m;
  g_run = R;
  gvec_reset_subregion();
  double StartTimeTotal = gvec_get_time();
  gvec_print_sep();
  print_date("%%% Sys date : ");
  gvec_print_sep();
  for (int i = 0; i < 18; i++) {
    char b[140];
    fprintf(gvec_out, "*%s  *\n", ffmt_A(b, 128, logo[i]));
  }
  gvec_print_sep();
  fprintf(gvec_out, "GVEC C PORT (of GVEC v1.5.1, commit a29d55d48776a135a1987cfb2026d001e3005957)\n");
  gvec_print_sep();
  readin_fill(parameterFile);
  int f0 = 0, m1 = -1;
  readin_getlogical("testdbg", &f0, 0);
  int testlevel = readin_getint("testlevel", &m1, 0);
  if (testlevel > 0) GVEC_ABORT("NotImplementedError", "testlevel > 0 (GVEC self tests) is not ported");
  gvec_enter_subregion("initialize");
  R->doRestart = restartFile && *restartFile;
  if (R->doRestart) {
    fprintf(gvec_out, "INIT RESTART ...\n");
    snprintf(R->RestartFile, sizeof R->RestartFile, "%s", restartFile);
    fprintf(gvec_out, "... DONE\n");
    gvec_print_sep();
  }
  init_output(R);
  init_analyze(0);
  R->iAnalyze = -1;
  functional_init(R);
  readin_ignored();
  init_solution(R);
  double StartTime = gvec_get_time();
  {
    char b[16];
    fprintf(gvec_out, " INITIALIZATION FINISHED! [%s sec ]\n", ffmt_F(b, 8, 2, StartTime - StartTimeTotal));
  }
  gvec_print_sep();
  gvec_exit_subregion("initialize");
  gvec_enter_subregion("Minimization");
  minimize(R, m->minimize_tol, m->maxIter);
  gvec_exit_subregion("Minimization");
  double EndTime = gvec_get_time();
  {
    char a[16], b[16];
    fprintf(gvec_out, " FUNCTIONAL MINIMISATION FINISHED! [%s sec ], corresponding to [%s msec/iteration ]\n",
            ffmt_F(a, 8, 2, EndTime - StartTime), ffmt_F(b, 8, 2, (EndTime - StartTime) / (double)R->iter * 1.e3));
  }
  gvec_enter_subregion("finalize-MHD3D");
  g_run = NULL;
  run_free(R);
  gvec_exit_subregion("finalize-MHD3D");
  gvec_enter_subregion("finalize");
  readin_finalize();
  gvec_exit_subregion("finalize");
  double EndTimeTotal = gvec_get_time();
  gvec_print_sep();
  print_date("%%% Sys date : ");
  gvec_print_sep();
  char a[16], b[16];
  if (gvec_n_warnings_occured == 0)
    fprintf(gvec_out, " GVEC SUCESSFULLY FINISHED! [%s sec ]\n", ffmt_F(a, 8, 2, EndTimeTotal - StartTimeTotal));
  else
    fprintf(gvec_out, " GVEC FINISHED! [%s sec ], WITH %s WARNINGS!!!!\n", ffmt_F(a, 8, 2, EndTimeTotal - StartTimeTotal),
            ffmt_I(b, 8, gvec_n_warnings_occured));
  gvec_print_sep();
  return 0;
}

int gvec_run_active(void) { return g_run != NULL; }

/* MODgvec_py_run cleanup: free what an aborted run left behind */
void gvec_run_cleanup(void) {
  gvec_run_t *R = g_run;
  g_run = NULL;
  run_free(R);
  readin_finalize();
  gvec_reset_subregion();
  gvec_n_warnings_occured = 0;
}

/* ================================================================================================ pygvec state */
/* MODgvec_py_state Init */
void gvec_post_init(const char *parameterFile) {
  if (g_post) gvec_post_finalize();
  g_post = run_new();
  g_post_initialized = 0;
  gvec_reset_subregion();
  gvec_enter_subregion("startup");
  for (int i = 0; i < 132; i++) fputc('=', gvec_out);
  fprintf(gvec_out, "\nGVEC POST ! GVEC POST ! GVEC POST ! GVEC POST\n");
  for (int i = 0; i < 132; i++) fputc('=', gvec_out);
  fputc('\n', gvec_out);
  gvec_exit_subregion("startup");
  readin_fill(parameterFile);
  gvec_enter_subregion("initialize");
  init_output(g_post);
  init_analyze(1);
  functional_init(g_post);
  readin_ignored();
  g_post_initialized = 1;
  gvec_exit_subregion("initialize");
}

/* MODgvec_py_state InitSolution */
void gvec_post_initsolution(void) {
  if (!g_post_initialized) GVEC_ABORT("InitializationError", "state is not initialized");
  gvec_enter_subregion("initialize solution");
  init_solution(g_post);
  gvec_exit_subregion("initialize solution");
}

/* MODgvec_py_state ReadState: ProjectName='POST_'//statefile up to '_State_', RestartFromState into dofs(0) */
void gvec_post_readstate(const char *statefile) {
  if (!g_post_initialized) GVEC_ABORT("InitializationError", "state is not initialized");
  gvec_run_t *R = g_post;
  gvec_enter_subregion("read statefile");
  char sf[256];
  snprintf(sf, sizeof sf, "%s", statefile); /* CHARACTER(LEN=255) */
  for (int n = (int)strlen(sf); n > 0 && sf[n - 1] == ' '; n--) sf[n - 1] = '\0';
  const char *p = strstr(sf, "_State_");
  snprintf(R->ProjectName, sizeof R->ProjectName, "POST_%.*s", p ? (int)(p - sf) : 0, sf);
  restart_from_state(R, sf, &DOFS(0));
  R->outputLevel = R->outputLevel - 1; /* outputLevel = outputLevel_r (restart_from_state sets outputLevel_r+1) */
  gvec_exit_subregion("read statefile");
}

/* MODgvec_py_state Finalize */
void gvec_post_finalize(void) {
  gvec_run_t *R = g_post;
  g_post = NULL;
  g_post_initialized = 0;
  run_free(R);
  readin_finalize();
  for (int i = 0; i < 132; i++) fputc('=', gvec_out);
  fprintf(gvec_out, "\nGVEC POST FINISHED !\n");
  for (int i = 0; i < 132; i++) fputc('=', gvec_out);
  fputc('\n', gvec_out);
  fflush(gvec_out);
}

int gvec_post_initialized(void) { return g_post_initialized; }
gvec_mhd3d *gvec_post_mhd3d(void) {
  if (!g_post_initialized) GVEC_ABORT("InitializationError", "state is not initialized");
  return g_post->m;
}
gvec_solvar *gvec_post_solution(void) {
  if (!g_post_initialized) GVEC_ABORT("InitializationError", "state is not initialized");
  return &g_post->dofs[3]; /* dofs(0) */
}
