#ifndef GVEC_RUN_H
#define GVEC_RUN_H
#include "mhd3d.h"
/* rungvec(parameterfile [, restartfile]) of GVEC v1.5.1: full run (init, solution init, minimization, output).
 * restartFile may be NULL or "". Returns 0; errors abort (gvec_abort_at). */
int gvec_run(const char *parameterFile, const char *restartFile);
/* 1 while a run is in progress (also after an abort that was caught by an abort handler, until cleanup) */
int gvec_run_active(void);
/* MODgvec_py_run cleanup: free a run left behind by an abort, FinalizeReadIn, reset the warning counter */
void gvec_run_cleanup(void);

/* pygvec state interface (MODgvec_py_state): one process-wide state, as in Fortran */
void gvec_post_init(const char *parameterFile);   /* Init */
void gvec_post_readstate(const char *statefile);  /* ReadState */
void gvec_post_initsolution(void);                /* InitSolution */
void gvec_post_finalize(void);                    /* Finalize; safe if not initialised */
int gvec_post_initialized(void);
gvec_mhd3d *gvec_post_mhd3d(void);                /* abort if not initialised */
gvec_solvar *gvec_post_solution(void);            /* dofs(0) */
#endif
