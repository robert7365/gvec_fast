#ifndef GVEC_SOL_VAR_H
#define GVEC_SOL_VAR_H
/* Solution variable of the MHD3D functional (src/functionals/mhd3d/sol_var_mhd3d.F90, v1.5.1):
 * X1, X2, LA as (nBase, modes) column-major blocks of one contiguous array q. */

typedef struct {
  int initialized;
  int nvars;          /* 3 */
  int varsize[2][3];  /* varsize[0][v] = nBase, varsize[1][v] = modes of variable v (X1, X2, LA) */
  long offset[4];
  double *q;
  double *X1, *X2, *LA;
  double W_MHD3D;
} gvec_solvar;

/* varsize = (nBase_X1, nBase_X2, nBase_LA, modes_X1, modes_X2, modes_LA), as in Fortran */
void gvec_solvar_init(gvec_solvar *s, const int varsize[6]);
void gvec_solvar_free(gvec_solvar *s);
void gvec_solvar_copy(gvec_solvar *s, const gvec_solvar *from);         /* (re)allocates s */
void gvec_solvar_set_scalar(gvec_solvar *s, double v);                  /* W_MHD3D = 0 */
void gvec_solvar_set(gvec_solvar *s, const gvec_solvar *from);           /* W copied */
void gvec_solvar_set_scaled(gvec_solvar *s, const gvec_solvar *from, double scal); /* W = 0 */
void gvec_solvar_norm_2(const gvec_solvar *s, double norm2[3]);
void gvec_solvar_axby(gvec_solvar *s, double a, const gvec_solvar *X, double b, const gvec_solvar *Y);

#endif
