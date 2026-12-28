#include "sol_var.h"
#include "gvec_util.h"
#include "vecmath.h"
#include <stdlib.h>
#include <string.h>

void gvec_solvar_init(gvec_solvar *s, const int varsize[6]) {
  if (s->initialized) {
    fprintf(gvec_out, " WARNING: REALLOCATION OF SOL_VAR_MHD3D!!\n");
    gvec_solvar_free(s);
  }
  memset(s, 0, sizeof *s);
  s->nvars = 3;
  for (int v = 0; v < 3; v++) { s->varsize[0][v] = varsize[v]; s->varsize[1][v] = varsize[3 + v]; }
  s->offset[0] = 0;
  for (int v = 0; v < 3; v++) s->offset[v + 1] = s->offset[v] + (long)s->varsize[0][v] * s->varsize[1][v];
  s->q = gvec_calloc((size_t)(s->offset[3] > 0 ? s->offset[3] : 1), sizeof(double));
  s->X1 = s->q + s->offset[0];
  s->X2 = s->q + s->offset[1];
  s->LA = s->q + s->offset[2];
  s->initialized = 1;
  s->W_MHD3D = 0.0; /* set_to(0.0) at the end of init */
}

void gvec_solvar_free(gvec_solvar *s) {
  if (!s->initialized) return;
  free(s->q);
  memset(s, 0, sizeof *s);
  s->nvars = -1;
  s->W_MHD3D = -1.0;
}

void gvec_solvar_copy(gvec_solvar *s, const gvec_solvar *from) {
  if (!from->initialized) GVEC_ABORT(NULL, "sol_var_MHD3D_copy: not initialized sol_var from which to copy!");
  if (s->initialized) {
    fprintf(gvec_out, " WARNING!! reinit of sol_var_MHD3D in copy\n");
    gvec_solvar_free(s);
  }
  int vs[6] = {from->varsize[0][0], from->varsize[0][1], from->varsize[0][2],
               from->varsize[1][0], from->varsize[1][1], from->varsize[1][2]};
  gvec_solvar_init(s, vs);
  memcpy(s->q, from->q, sizeof(double) * (size_t)s->offset[3]);
  s->W_MHD3D = from->W_MHD3D;
}

void gvec_solvar_set_scalar(gvec_solvar *s, double v) {
  if (!s->initialized) GVEC_ABORT(NULL, "sol_var_MHD3D not initialized in set_to!");
  for (long i = 0; i < s->offset[3]; i++) s->q[i] = v;
  s->W_MHD3D = 0.0;
}

void gvec_solvar_set(gvec_solvar *s, const gvec_solvar *from) {
  if (!from->initialized) GVEC_ABORT(NULL, "sol_var_MHD3D_set_to: not initialized sol_var from which to set!");
  memcpy(s->q, from->q, sizeof(double) * (size_t)s->offset[3]);
  s->W_MHD3D = from->W_MHD3D;
}

void gvec_solvar_set_scaled(gvec_solvar *s, const gvec_solvar *from, double scal) {
  if (!from->initialized) GVEC_ABORT(NULL, "sol_var_MHD3D_set_to: not initialized sol_var from which to set!");
  for (long i = 0; i < s->offset[3]; i++) s->q[i] = scal * from->q[i];
  s->W_MHD3D = 0.0;
}

/* SUM(X*X) over the 2-D array. sf is polymorphic, so gfortran uses the strided descriptor path: a plain scalar
 * loop, each product rounded (vmulsd) and added in order (vaddsd), no FMA (disassembly of sol_var_mhd3d.F90.o). */
void gvec_solvar_norm_2(const gvec_solvar *s, double norm2[3]) {
  if (!s->initialized) GVEC_ABORT(NULL, "taking the norm of a sol_var that is not initialized");
  const double *v[3] = {s->X1, s->X2, s->LA};
  for (int k = 0; k < 3; k++) {
    size_t n = (size_t)s->varsize[0][k] * (size_t)s->varsize[1][k];
    const double *x = v[k];
    double acc = 0.0;
    for (size_t i = 0; i < n; i++) {
      double p = x[i] * x[i];
      GVEC_NOFUSE(p);
      acc = acc + p;
    }
    norm2[k] = acc;
  }
}

void gvec_solvar_axby(gvec_solvar *s, double a, const gvec_solvar *X, double b, const gvec_solvar *Y) {
  if (!X->initialized) GVEC_ABORT(NULL, "AXBY: X not initialized");
  if (!Y->initialized) GVEC_ABORT(NULL, "AXBY: Y not initialized");
  for (long i = 0; i < s->offset[3]; i++) s->q[i] = a * X->q[i] + b * Y->q[i];
}
