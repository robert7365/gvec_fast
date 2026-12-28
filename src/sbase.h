#ifndef GVEC_SBASE_H
#define GVEC_SBASE_H
/* Radial grid (MODgvec_sGrid, src/grid/sgrid.F90) and radial basis (MODgvec_sBase, src/base/sbase.F90), v1.5.1.
 * Only the B-spline type (continuity = deg-1) is ported; this is the only type used by the project and the
 * reference cases. Fortran index ranges are kept through the accessor macros below; values that are indices
 * (base_offset, iElem, jmin) are 1-based like in Fortran. */
#include "bspline.h"

enum { GRID_TYPE_CUSTOM = -1, GRID_TYPE_UNIFORM = 0, GRID_TYPE_SQRT_S = 1, GRID_TYPE_S2 = 2, GRID_TYPE_BUMP = 3,
       GRID_TYPE_BUMP_EDGE = 4 };
enum { BC_TYPE_OPEN = 1, BC_TYPE_NEUMANN = 2, BC_TYPE_DIRICHLET = 3, BC_TYPE_SYMM = 4, BC_TYPE_SYMMZERO = 5,
       BC_TYPE_ANTISYMM = 6, NBC_TYPES = 6 };
enum { BC_AXIS = 1, BC_EDGE = 2 };
enum { DERIV_S = 1, DERIV_S_S = 2 };

typedef struct {
  int nElems, grid_type;
  double *sp; /* sp(0:nElems) -> sp[0..nElems] */
  double *ds; /* ds(1:nElems) -> ds[0..nElems-1] */
} gvec_sgrid;

void gvec_sgrid_init(gvec_sgrid *g, int nElems, int grid_type, const double *sp_in /* NULL or [nElems+1] */);
void gvec_sgrid_free(gvec_sgrid *g);
int gvec_sgrid_find_elem(const gvec_sgrid *g, double x); /* 1-based */

typedef struct {
  int deg, degGP, continuity, nGP, nBase;
  const gvec_sgrid *grid;
  double *xi_GP, *w_GPloc;  /* (0:degGP) */
  double *w_GP, *s_GP;      /* (1:nGP)  -> [0..nGP-1] */
  double *s_IP;             /* (1:nBase)-> [0..nBase-1] */
  int *base_offset;         /* (1:nElems) -> [0..nElems-1], values 1-based */
  double *base_GP, *base_ds_GP; /* (0:degGP,0:deg,1:nElems) */
  double *base_dsAxis;      /* (0:deg,1:deg+1) */
  double *base_dsEdge;      /* (0:deg,nBase-deg:nBase) */
  int *nDOF_BC;             /* (-(deg+1):NBC_TYPES) */
  double *A_Axis, *invA_Axis, *R_Axis, *AR_Axis; /* (1:deg+1,1:deg+1,-(deg+1):NBC_TYPES) */
  double *A_Edge, *invA_Edge, *R_Edge, *AR_Edge; /* (nBase-deg:nBase,nBase-deg:nBase,1:NBC_TYPES) */
  gvec_banded mass;
  gvec_bspl bspl;
  gvec_interpol interpol;
} gvec_sbase;

/* element accessors with Fortran indices */
#define SB_GP(sb, a, k, i, e) (a)[(k) + ((sb)->degGP + 1) * ((i) + ((sb)->deg + 1) * ((e) - 1))]
#define SB_DSAXIS(sb, d, j) (sb)->base_dsAxis[(d) + ((sb)->deg + 1) * ((j) - 1)]
#define SB_DSEDGE(sb, d, j) (sb)->base_dsEdge[(d) + ((sb)->deg + 1) * ((j) - ((sb)->nBase - (sb)->deg))]
#define SB_NDOF(sb, ibc) (sb)->nDOF_BC[(ibc) + (sb)->deg + 1]
#define SB_AX(sb, a, i, j, ibc) (a)[((i) - 1) + ((sb)->deg + 1) * (((j) - 1) + ((sb)->deg + 1) * ((ibc) + (sb)->deg + 1))]
#define SB_ED(sb, a, i, j, ibc) (a)[((i) - ((sb)->nBase - (sb)->deg)) + ((sb)->deg + 1) * (((j) - ((sb)->nBase - (sb)->deg)) + ((sb)->deg + 1) * ((ibc) - 1))]

void gvec_sbase_init(gvec_sbase *sb, int deg, int continuity, const gvec_sgrid *grid, int degGP);
void gvec_sbase_free(gvec_sbase *sb);
/* evaluate all deg+1 basis functions (or derivative) at x; returns iElem (1-based) */
int gvec_sbase_eval(const gvec_sbase *sb, double x, int deriv, double *base_x);
double gvec_sbase_evalDOF_base(const gvec_sbase *sb, int iElem, const double *base_x, const double *DOFs);
double gvec_sbase_evalDOF_s(const gvec_sbase *sb, double x, int deriv, const double *DOFs);
/* DOFs (nBase, nd) column-major; y[nd] (DGEMV 'T' as in Fortran) */
void gvec_sbase_evalDOF2D_s(const gvec_sbase *sb, double x, int nd, int deriv, const double *DOFs, double *y);
void gvec_sbase_evalDOF_GP(const gvec_sbase *sb, int deriv, const double *DOFs, double *y_GP);
void gvec_sbase_initDOF(const gvec_sbase *sb, const double *g_IP, double *DOFs);
void gvec_sbase_applyBCtoDOF(const gvec_sbase *sb, double *DOFs, const int BC_Type[2], const double BC_val[2]);
void gvec_sbase_applyBCtoRHS(const gvec_sbase *sb, double *RHS, const int BC_Type[2]);
int gvec_sbase_same(const gvec_sbase *a, const gvec_sbase *b);
/* change of radial base: old_data has the radial index along dimension 3-iterDim (Fortran convention):
 * iterDim=2: data (nBase, iterSize) column-major. iterDim=1: data (iterSize, nBase). */
void gvec_sbase_change_base(const gvec_sbase *sb, const gvec_sbase *old, int iterDim, int iterSize,
                            const double *old_data, double *sf_data);

/* Legendre-Gauss nodes and weights on [-1,1] (basis1d.F90) */
void gvec_legendre_gauss(int N, double *xGP, double *wGP);

#endif
