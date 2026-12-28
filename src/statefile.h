#ifndef GVEC_STATEFILE_H
#define GVEC_STATEFILE_H
#include <stddef.h>
/* GVEC state file (<Project>_State_<outputLevel:I4.4>_<fileID:I8.8>.dat), format of
 * WriteState / ReadState in GVEC v1.5.1 (src/restart/restart.F90, src/readstate/readstate.F90).
 * See docs/design_io_formats.md section 1. */

enum { GVEC_X1 = 0, GVEC_X2 = 1, GVEC_LA = 2 };

typedef struct {
  int nbase, deg, continuity, modes, sin_cos, excl_mn_zero;
} gvec_state_base;

typedef struct {
  int outputLevel, fileID;
  int nElems, grid_type;
  double *sp;                 /* [nElems+1] */
  int nfp, degGP, mn_nyq[2], which_hmap;
  gvec_state_base base[3];    /* X1, X2, LA */
  int *mn[3];                 /* [2*modes]: m, n (n includes nfp) for each mode */
  double *dofs[3];            /* [modes*nbase], mode-major: dofs[iMode*nbase + ib] = X(ib,iMode) */
  double *profiles;           /* [nbase_X1 * 5]: per interpolation point s_IP, Phi, chi, iota, pressure */
  double a_minor, r_major, volume;
} gvec_state_file;

/* read a state file (list-directed, comment lines skipped); returns 0 on success, aborts on format errors */
int gvec_statefile_read(const char *filename, gvec_state_file *st);
/* write in exactly the Fortran layout */
int gvec_statefile_write(const char *filename, const gvec_state_file *st);
/* file name: <project>_State_<level>_<id>.dat */
void gvec_statefile_name(char *buf, size_t n, const char *project, int outputLevel, int fileID);
void gvec_statefile_free(gvec_state_file *st);

#endif
