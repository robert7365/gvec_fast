#ifndef GVEC_BFF_H
#define GVEC_BFF_H
/* Boundary from a netCDF file (src/readstate/boundaryFromFile.F90, v1.5.1): group "boundary" of a G-frame file,
 * boundary points X,Y(ntheta,nzeta) in the N-B plane, converted to Fourier modes of the X1/X2 bases. */
#include "fbase.h"

typedef struct {
  int nfp, m_max, n_max, ntheta, nzeta, lasym;
  double *theta, *zeta;  /* (ntheta), (nzeta) */
  double *X, *Y;         /* (ntheta, nzeta) column-major */
  char ncfile[1024];
} gvec_bff;

void gvec_bff_new(gvec_bff *b, const char *filename);
void gvec_bff_free(gvec_bff *b);
/* X1_b[x1->modes], X2_b[x2->modes] */
void gvec_bff_convert_to_modes(const gvec_bff *b, const gvec_fbase *x1, const gvec_fbase *x2, double *X1_b, double *X2_b,
                               double scale_minor_radius);

/* sin_cos_map(1:3) = "_sin_   ", "_cos_   ", "_sincos_" (CHARACTER(LEN=8)) */
const char *gvec_sin_cos_map(int sin_cos);

#endif
