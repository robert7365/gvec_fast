#include "sbase.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "linalg.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double PI = 3.14159265358979323846264338327950288; /* ACOS(-1.0_wp) */

/* ================================================================ sgrid */
static int sgrid_test_called = 0; /* banner only for the first sGrid of the process, see fbase.c */

void gvec_sgrid_init(gvec_sgrid *g, int nElems, int grid_type, const double *sp_in) {
  int banner = !sgrid_test_called;
  if (banner) { /* '(4X,A,I6,A,I3,A)' */
    char a[8], b[8];
    fprintf(gvec_out, "    INIT sGrid type nElems= %s grid_type= %s ...\n", ffmt_I(a, 6, nElems), ffmt_I(b, 3, grid_type));
  }
  g->nElems = nElems;
  g->grid_type = grid_type;
  g->sp = gvec_malloc(sizeof(double) * (size_t)(nElems + 1));
  g->ds = gvec_malloc(sizeof(double) * (size_t)nElems);
  if (sp_in) {
    if (fabs(sp_in[0]) > 2.220446049250313e-16 || fabs(sp_in[nElems] - 1.0) > 2.220446049250313e-16)
      GVEC_ABORT(NULL, "sGrid_init: sp_in(0) and sp_in(nElems) should be 0 and 1!");
    memcpy(g->sp, sp_in, sizeof(double) * (size_t)(nElems + 1));
  } else {
    for (int i = 0; i <= nElems; i++) g->sp[i] = (double)i / (double)nElems;
    for (int i = 0; i <= nElems; i++) {
      double s = g->sp[i];
      switch (grid_type) {
        case GRID_TYPE_UNIFORM: break;
        case GRID_TYPE_SQRT_S: g->sp[i] = sqrt(s); break;
        case GRID_TYPE_S2: g->sp[i] = s * s; break;
        case GRID_TYPE_BUMP: g->sp[i] = s - 0.05 * sin(PI * 2.0 * s); break;
        case GRID_TYPE_BUMP_EDGE: {
          double t = s - 0.4, u = 1.0 - 0.4;
          g->sp[i] = (s - 0.75 * ((t * t * t) + 0.4 * 0.4 * 0.4)) / (1.0 - 0.75 * ((u * u * u) + 0.4 * 0.4 * 0.4));
          break;
        }
        default: GVEC_ABORT(NULL, "given grid type does not exist");
      }
    }
  }
  for (int i = 1; i <= nElems; i++) g->ds[i - 1] = g->sp[i] - g->sp[i - 1];
  if (banner) {
    fprintf(gvec_out, "    ... DONE\n");
    sgrid_test_called = 1;
  }
}

void gvec_sgrid_free(gvec_sgrid *g) { free(g->sp); free(g->ds); g->sp = g->ds = NULL; }

int gvec_sgrid_find_elem(const gvec_sgrid *g, double x) {
  int n = g->nElems;
  double xloc = fmin(1.0, fmax(0.0, x));
  if (xloc < g->sp[0] + g->ds[0]) return 1;
  if (xloc >= g->sp[n] - g->ds[n - 1]) return n;
  switch (g->grid_type) {
    case GRID_TYPE_UNIFORM: return (int)ceil(xloc * (double)n);
    case GRID_TYPE_S2: return (int)ceil(sqrt(xloc) * (double)n);
    case GRID_TYPE_SQRT_S: return (int)ceil((xloc * xloc) * (double)n);
  }
  int low = 1, high = n - 1, iElem = (low + high) / 2 + 1;
  while (xloc < g->sp[iElem - 1] || xloc >= g->sp[iElem]) {
    if (xloc < g->sp[iElem - 1]) high = iElem - 1; else low = iElem;
    iElem = (low + high) / 2 + 1;
  }
  return iElem;
}

/* ================================================================ Legendre-Gauss (basis1d.F90) */
static void legendre_poly_and_deriv(int N, double x, double *L, double *Lder) {
  if (N == 0) { *L = 1.0; *Lder = 0.0; }
  else if (N == 1) { *L = x; *Lder = 1.0; }
  else {
    double Lm2 = 1.0, Lm1 = x, Dm2 = 0.0, Dm1 = 1.0, l = 0, ld = 0;
    for (int i = 2; i <= N; i++) {
      l = ((double)(2 * i - 1) * x * Lm1 - (double)(i - 1) * Lm2) / (double)i;
      ld = Dm2 + (double)(2 * i - 1) * Lm1;
      Lm2 = Lm1; Lm1 = l; Dm2 = Dm1; Dm1 = ld;
    }
    *L = l; *Lder = ld;
  }
  *L = *L * sqrt((double)N + 0.5);
  *Lder = *Lder * sqrt((double)N + 0.5);
}

void gvec_legendre_gauss(int N, double *xGP, double *wGP) {
  const int nIter = 10;
  const double Tol = 1.0e-15;
  if (N == 0) { xGP[0] = 0.0; if (wGP) wGP[0] = 2.0; return; }
  if (N == 1) {
    xGP[0] = -sqrt(1.0 / 3.0); xGP[1] = -xGP[0];
    if (wGP) { wGP[0] = 1.0; wGP[1] = 1.0; }
    return;
  }
  double cheb_tmp = 2.0 * atan(1.0) / (double)(N + 1);
  double L, Ld;
  for (int iGP = 0; iGP <= (N + 1) / 2 - 1; iGP++) {
    xGP[iGP] = -cos(cheb_tmp * (double)(2 * iGP + 1));
    int iter;
    for (iter = 0; iter <= nIter; iter++) {
      legendre_poly_and_deriv(N + 1, xGP[iGP], &L, &Ld);
      double dx = -L / Ld;
      xGP[iGP] = xGP[iGP] + dx;
      if (fabs(dx) < Tol * fabs(xGP[iGP])) break;
    }
    if (iter > nIter) GVEC_ABORT(NULL, "ERROR: Legendre Gauss nodes could not be computed up to desired precision. Code stopped!");
    legendre_poly_and_deriv(N + 1, xGP[iGP], &L, &Ld);
    xGP[N - iGP] = -xGP[iGP];
    if (wGP) {
      wGP[iGP] = (double)(2 * N + 3) / ((1.0 - xGP[iGP] * xGP[iGP]) * Ld * Ld);
      wGP[N - iGP] = wGP[iGP];
    }
  }
  if (N % 2 == 0) {
    xGP[N / 2] = 0.0;
    legendre_poly_and_deriv(N + 1, xGP[N / 2], &L, &Ld);
    if (wGP) wGP[N / 2] = (double)(2 * N + 3) / (Ld * Ld);
  }
}

/* ================================================================ sbase */
static void sbase_alloc(gvec_sbase *sb) {
  int nE = sb->grid->nElems, dGP = sb->degGP, deg = sb->deg, nB = sb->nBase, d1 = deg + 1;
  int nbc = deg + 1 + NBC_TYPES + 1;
  sb->xi_GP = gvec_calloc((size_t)dGP + 1, sizeof(double));
  sb->w_GPloc = gvec_calloc((size_t)dGP + 1, sizeof(double));
  sb->w_GP = gvec_calloc((size_t)(dGP + 1) * nE, sizeof(double));
  sb->s_GP = gvec_calloc((size_t)(dGP + 1) * nE, sizeof(double));
  sb->base_GP = gvec_calloc((size_t)(dGP + 1) * d1 * nE, sizeof(double));
  sb->base_ds_GP = gvec_calloc((size_t)(dGP + 1) * d1 * nE, sizeof(double));
  sb->base_offset = gvec_malloc(sizeof(int) * (size_t)nE);
  for (int i = 0; i < nE; i++) sb->base_offset[i] = -1;
  sb->base_dsAxis = gvec_calloc((size_t)d1 * d1, sizeof(double));
  sb->base_dsEdge = gvec_calloc((size_t)d1 * d1, sizeof(double));
  sb->nDOF_BC = gvec_calloc((size_t)nbc, sizeof(int));
  size_t na = (size_t)d1 * d1 * nbc, ne = (size_t)d1 * d1 * NBC_TYPES;
  sb->A_Axis = gvec_calloc(na, sizeof(double));
  sb->invA_Axis = gvec_calloc(na, sizeof(double));
  sb->R_Axis = gvec_calloc(na, sizeof(double));
  sb->AR_Axis = gvec_calloc(na, sizeof(double)); /* Fortran leaves it uninitialized; only set entries are used */
  sb->A_Edge = gvec_calloc(ne, sizeof(double));
  sb->invA_Edge = gvec_calloc(ne, sizeof(double));
  sb->R_Edge = gvec_calloc(ne, sizeof(double));
  sb->AR_Edge = gvec_calloc(ne, sizeof(double));
  for (int ibc = -(deg + 1); ibc <= NBC_TYPES; ibc++)
    for (int i = 0; i <= deg; i++) {
      SB_AX(sb, sb->A_Axis, 1 + i, 1 + i, ibc) = 1.0;
      SB_AX(sb, sb->invA_Axis, 1 + i, 1 + i, ibc) = 1.0;
      SB_AX(sb, sb->R_Axis, 1 + i, 1 + i, ibc) = 1.0;
    }
  for (int ibc = 1; ibc <= NBC_TYPES; ibc++)
    for (int i = 0; i <= deg; i++) {
      SB_ED(sb, sb->A_Edge, nB - deg + i, nB - deg + i, ibc) = 1.0;
      SB_ED(sb, sb->invA_Edge, nB - deg + i, nB - deg + i, ibc) = 1.0;
      SB_ED(sb, sb->R_Edge, nB - deg + i, nB - deg + i, ibc) = 1.0;
    }
}

/* small dense helpers on column-major n x n blocks */
static void transpose(int n, const double *a, double *t) {
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t[j + n * i] = a[i + n * j];
}

/* precondition axis BC matrix (both the iBC loop and the m loop use the same sequence):
 * getLU(nD, A_s^T) -> A_s = (PL)^T, A_r = SOLVEMAT(U^T, A_r); R; AR; invA
 * (-Wmaybe-uninitialized on AsT is a false positive: transpose() fills the nD x nD block that getLU reads) */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
static void axis_precond(gvec_sbase *sb, int ibc, int nD) {
  int d1 = sb->deg + 1;
  double As[64 * 64], AsT[64 * 64], PL[64 * 64], U[64 * 64], UT[64 * 64], Ar[64 * 64], X[64 * 64], full[64 * 64];
  int nr = d1 - nD;
  for (int i = 1; i <= nD; i++) for (int j = 1; j <= nD; j++) As[(i - 1) + nD * (j - 1)] = SB_AX(sb, sb->A_Axis, i, j, ibc);
  transpose(nD, As, AsT);
  la_getLU(nD, AsT, PL, U);
  for (int i = 1; i <= nD; i++) for (int j = 1; j <= nD; j++) SB_AX(sb, sb->A_Axis, i, j, ibc) = PL[(j - 1) + nD * (i - 1)];
  if (nr > 0) {
    transpose(nD, U, UT);
    for (int i = 1; i <= nD; i++) for (int j = 1; j <= nr; j++) Ar[(i - 1) + nD * (j - 1)] = SB_AX(sb, sb->A_Axis, i, nD + j, ibc);
    la_solve(nD, UT, nr, Ar, X);
    for (int i = 1; i <= nD; i++) for (int j = 1; j <= nr; j++) SB_AX(sb, sb->A_Axis, i, nD + j, ibc) = X[(i - 1) + nD * (j - 1)];
  }
  /* R_axis(1:nD,:)=0 ; R_axis(nD+1:deg+1,1:nD) = -TRANSPOSE(SOLVEMAT(A_s, A_r)) */
  for (int i = 1; i <= nD; i++) for (int j = 1; j <= d1; j++) SB_AX(sb, sb->R_Axis, i, j, ibc) = 0.0;
  if (nr > 0) {
    for (int i = 1; i <= nD; i++) for (int j = 1; j <= nD; j++) As[(i - 1) + nD * (j - 1)] = SB_AX(sb, sb->A_Axis, i, j, ibc);
    for (int i = 1; i <= nD; i++) for (int j = 1; j <= nr; j++) Ar[(i - 1) + nD * (j - 1)] = SB_AX(sb, sb->A_Axis, i, nD + j, ibc);
    la_solve(nD, As, nr, Ar, X); /* X (nD, nr) */
    for (int i = 1; i <= nr; i++) for (int j = 1; j <= nD; j++) SB_AX(sb, sb->R_Axis, nD + i, j, ibc) = -X[(j - 1) + nD * (i - 1)];
  }
  for (int j = 1; j <= d1; j++) {
    for (int i = 1; i <= nD; i++) SB_AX(sb, sb->AR_Axis, i, j, ibc) = SB_AX(sb, sb->A_Axis, i, j, ibc);
    for (int i = nD + 1; i <= d1; i++) SB_AX(sb, sb->AR_Axis, i, j, ibc) = SB_AX(sb, sb->R_Axis, i, j, ibc);
  }
  for (int i = 1; i <= d1; i++) for (int j = 1; j <= d1; j++) full[(i - 1) + d1 * (j - 1)] = SB_AX(sb, sb->A_Axis, i, j, ibc);
  la_inv(d1, full, X);
  for (int i = 1; i <= d1; i++) for (int j = 1; j <= d1; j++) SB_AX(sb, sb->invA_Axis, i, j, ibc) = X[(i - 1) + d1 * (j - 1)];
}
#pragma GCC diagnostic pop

static int sbase_test_called = 0;

void gvec_sbase_init(gvec_sbase *sb, int deg, int continuity, const gvec_sgrid *grid, int degGP) {
  memset(sb, 0, sizeof *sb);
  int banner = !sbase_test_called; /* first sBase of the process only, see fbase.c */
  if (banner) { /* '(4X,A,3(A,I3),A)' */
    char a[8], b[8], c[8];
    fprintf(gvec_out, "    INIT sBase type: degree= %s gauss points per elem = %s continuity= %s ...\n", ffmt_I(a, 3, deg),
            ffmt_I(b, 3, degGP), ffmt_I(c, 3, continuity));
  }
  if (degGP < deg) GVEC_ABORT("InvalidParameterError", "error in sbase: degGP must be > deg!");
  if (continuity != deg - 1)
    GVEC_ABORT("InvalidParameterError", "sbase: only the B-spline basis (continuity=deg-1) is ported, got continuity=%d", continuity);
  if (deg > 60 || degGP > 60) GVEC_ABORT("InvalidParameterError", "sbase: degree too large");
  sb->deg = deg; sb->continuity = continuity; sb->grid = grid; sb->degGP = degGP;
  int nE = grid->nElems;
  sb->nGP = (degGP + 1) * nE;
  sb->nBase = nE + deg;
  int nB = sb->nBase;
  sbase_alloc(sb);
  gvec_legendre_gauss(degGP, sb->xi_GP, sb->w_GPloc);
  for (int e = 1; e <= nE; e++)
    for (int k = 0; k <= degGP; k++) {
      int g = (degGP + 1) * (e - 1) + k;
      sb->w_GP[g] = 0.5 * sb->w_GPloc[k] * grid->ds[e - 1];
      sb->s_GP[g] = grid->sp[e - 1] + 0.5 * (sb->xi_GP[k] + 1.0) * grid->ds[e - 1];
    }
  /* spline basis */
  gvec_bspl_init(&sb->bspl, deg, nE, grid->sp);
  if (sb->bspl.nbasis != nB) GVEC_ABORT(NULL, "problem with bspl basis");
  double vals[64];
  for (int e = 1; e <= nE; e++) {
    int j = (degGP + 1) * (e - 1), imin = -1, jmin;
    for (int iGP = 0; iGP <= degGP; iGP++) {
      gvec_bspl_eval_basis(&sb->bspl, sb->s_GP[j + iGP], vals, &jmin);
      if (iGP == 0) imin = jmin; else if (jmin != imin) GVEC_ABORT(NULL, "problem, GP are not in one element!");
      for (int i = 0; i <= deg; i++) SB_GP(sb, sb->base_GP, iGP, i, e) = vals[i];
    }
    for (int iGP = 0; iGP <= degGP; iGP++) {
      gvec_bspl_eval_deriv(&sb->bspl, sb->s_GP[j + iGP], vals, &jmin);
      if (iGP == 0) imin = jmin; else if (jmin != imin) GVEC_ABORT(NULL, "problem, GP are not in one element!");
      for (int i = 0; i <= deg; i++) SB_GP(sb, sb->base_ds_GP, iGP, i, e) = vals[i];
    }
    sb->base_offset[e - 1] = imin;
  }
  int imin;
  gvec_bspl_eval_basis_and_n_derivs(&sb->bspl, grid->sp[0], deg, sb->base_dsAxis, deg + 1, &imin);
  if (imin != 1) GVEC_ABORT(NULL, "problem eval_deriv left");
  gvec_bspl_eval_basis_and_n_derivs(&sb->bspl, grid->sp[nE], deg, sb->base_dsEdge, deg + 1, &imin);
  if (imin != nB - deg) GVEC_ABORT(NULL, "problem eval_deriv right");
  gvec_interpol_init(&sb->interpol, &sb->bspl);
  sb->s_IP = gvec_malloc(sizeof(double) * (size_t)nB);
  memcpy(sb->s_IP, sb->interpol.tau, sizeof(double) * (size_t)nB);

  /* mass matrix */
  gvec_banded_init(&sb->mass, nB, deg, deg);
  for (int e = 1; e <= nE; e++) {
    int jm = sb->base_offset[e - 1];
    for (int i = 0; i <= deg; i++)
      for (int j = 0; j <= deg; j++) {
        double s = 0.0;
        for (int k = 0; k <= degGP; k++)
          s += sb->w_GP[(degGP + 1) * (e - 1) + k] * SB_GP(sb, sb->base_GP, k, i, e) * SB_GP(sb, sb->base_GP, k, j, e);
        gvec_banded_add(&sb->mass, jm + i, jm + j, s);
      }
  }
  gvec_banded_factorize(&sb->mass);

  /* strong boundary conditions */
  int d1 = deg + 1, BC_derivs[64];
  for (int ibc = 1; ibc <= NBC_TYPES; ibc++) {
    int nD = 0, diri = 0, odd_even = 0;
    switch (ibc) {
      case BC_TYPE_OPEN: nD = 0; break;
      case BC_TYPE_NEUMANN: nD = 1; diri = 0; odd_even = 0; break;
      case BC_TYPE_DIRICHLET: nD = 1; diri = 1; odd_even = 0; break;
      case BC_TYPE_SYMM: nD = (deg + 1) / 2; diri = 0; odd_even = 0; break;
      case BC_TYPE_SYMMZERO: nD = 1 + (deg + 1) / 2; diri = 1; odd_even = 0; break;
      case BC_TYPE_ANTISYMM: nD = 1 + deg / 2; diri = 1; odd_even = 1; break;
    }
    SB_NDOF(sb, ibc) = nD;
    if (!(nD > 0 && deg > 0)) continue;
    if (diri == 1) BC_derivs[1] = 0;
    for (int i = diri + 1; i <= nD; i++) BC_derivs[i] = 2 * (i - diri) - (1 - odd_even);
    for (int i = diri + 1; i <= nD; i++) {
      int drv = BC_derivs[i];
      double da = SB_DSAXIS(sb, drv, i), de = SB_DSEDGE(sb, drv, nB + 1 - i);
      for (int j = 1; j <= d1; j++) SB_AX(sb, sb->A_Axis, i, j, ibc) = SB_DSAXIS(sb, drv, j) / da;
      for (int j = nB - deg; j <= nB; j++) SB_ED(sb, sb->A_Edge, nB + 1 - i, j, ibc) = SB_DSEDGE(sb, drv, j) / de;
    }
    /* axis: LU preconditioning, R, AR (the INV of A_axis is done in axis_precond) */
    axis_precond(sb, ibc, nD);
    /* edge: upper right triangular part to zero, normalize diagonal */
    for (int j = 1; j <= nD; j++)
      for (int i = j + 1; i <= nD; i++) {
        double f = SB_ED(sb, sb->A_Edge, nB + 1 - i, nB + 1 - j, ibc) / SB_ED(sb, sb->A_Edge, nB + 1 - j, nB + 1 - j, ibc);
        for (int c = nB - deg; c <= nB; c++)
          SB_ED(sb, sb->A_Edge, nB + 1 - i, c, ibc) = SB_ED(sb, sb->A_Edge, nB + 1 - i, c, ibc) - SB_ED(sb, sb->A_Edge, nB + 1 - j, c, ibc) * f;
      }
    for (int i = diri + 1; i <= nD; i++) {
      double dg = SB_ED(sb, sb->A_Edge, nB + 1 - i, nB + 1 - i, ibc);
      for (int c = nB - deg; c <= nB; c++) SB_ED(sb, sb->A_Edge, nB + 1 - i, c, ibc) = SB_ED(sb, sb->A_Edge, nB + 1 - i, c, ibc) / dg;
    }
    /* R_edge(nB-deg:nB-nD, nB+1-nD:nB) = -TRANSPOSE(SOLVEMAT(A_edge(B_s), A_edge(B_r))) ; R_edge(nB+1-nD:nB,:)=0 */
    {
      int nr = d1 - nD;
      double Bs[64 * 64], Br[64 * 64], X[64 * 64];
      for (int i = 1; i <= nD; i++) for (int j = 1; j <= nD; j++) Bs[(i - 1) + nD * (j - 1)] = SB_ED(sb, sb->A_Edge, nB - nD + i, nB - nD + j, ibc);
      for (int i = 1; i <= nD; i++) for (int j = 1; j <= nr; j++) Br[(i - 1) + nD * (j - 1)] = SB_ED(sb, sb->A_Edge, nB - nD + i, nB - deg - 1 + j, ibc);
      if (nr > 0) {
        la_solve(nD, Bs, nr, Br, X);
        for (int i = 1; i <= nr; i++) for (int j = 1; j <= nD; j++) SB_ED(sb, sb->R_Edge, nB - deg - 1 + i, nB - nD + j, ibc) = -X[(j - 1) + nD * (i - 1)];
      }
      for (int i = nB + 1 - nD; i <= nB; i++) for (int j = nB - deg; j <= nB; j++) SB_ED(sb, sb->R_Edge, i, j, ibc) = 0.0;
      for (int j = nB - deg; j <= nB; j++) {
        for (int i = nB - deg; i <= nB - nD; i++) SB_ED(sb, sb->AR_Edge, i, j, ibc) = SB_ED(sb, sb->R_Edge, i, j, ibc);
        for (int i = nB + 1 - nD; i <= nB; i++) SB_ED(sb, sb->AR_Edge, i, j, ibc) = SB_ED(sb, sb->A_Edge, i, j, ibc);
      }
      double full[64 * 64];
      for (int i = 0; i < d1; i++) for (int j = 0; j < d1; j++) full[i + d1 * j] = SB_ED(sb, sb->A_Edge, nB - deg + i, nB - deg + j, ibc);
      la_inv(d1, full, X);
      for (int i = 0; i < d1; i++) for (int j = 0; j < d1; j++) SB_ED(sb, sb->invA_Edge, nB - deg + i, nB - deg + j, ibc) = X[i + d1 * j];
    }
  }
  /* m-dependent axis BCs (index -m), m = 0 .. deg+1 */
  SB_NDOF(sb, 0) = SB_NDOF(sb, BC_TYPE_SYMM);
  for (int i = 1; i <= d1; i++) for (int j = 1; j <= d1; j++) SB_AX(sb, sb->A_Axis, i, j, 0) = SB_AX(sb, sb->A_Axis, i, j, BC_TYPE_SYMM);
  for (int par = 1; par >= 0; par--) { /* odd m first, then even m (Fortran loop order) */
    for (int m = (par ? 1 : 2); m <= deg + 1; m += 2) {
      int ibc = -m;
      int nD = par ? 1 + deg / 2 + (m - 1) / 2 : 1 + (deg + 1) / 2 + (m - 2) / 2;
      SB_NDOF(sb, ibc) = nD;
      if (nD == deg + 1) continue;
      int i = 1;
      BC_derivs[1] = 0;
      for (int drv = 1; drv <= m - 1; drv++) BC_derivs[++i] = drv;
      for (int drv = m + 1; drv <= deg; drv += 2) BC_derivs[++i] = drv;
      if (i != nD) GVEC_ABORT(NULL, "DEBUG m, i NE nD");
      for (i = 2; i <= nD; i++) {
        int drv = BC_derivs[i];
        double da = SB_DSAXIS(sb, drv, i);
        for (int j = 1; j <= d1; j++) SB_AX(sb, sb->A_Axis, i, j, ibc) = SB_DSAXIS(sb, drv, j) / da;
      }
    }
  }
  for (int m = 0; m <= deg + 1; m++) {
    int ibc = -m, nD = SB_NDOF(sb, ibc);
    if (nD < deg + 1) axis_precond(sb, ibc, nD);
    else
      for (int i = 1; i <= d1; i++)
        for (int j = 1; j <= d1; j++) {
          SB_AX(sb, sb->R_Axis, i, j, ibc) = 0.0;
          SB_AX(sb, sb->AR_Axis, i, j, ibc) = SB_AX(sb, sb->A_Axis, i, j, ibc);
          SB_AX(sb, sb->invA_Axis, i, j, ibc) = SB_AX(sb, sb->A_Axis, i, j, ibc);
        }
  }
  if (banner) {
    fprintf(gvec_out, "    ... DONE\n");
    sbase_test_called = 1;
  }
}

void gvec_sbase_free(gvec_sbase *sb) {
  free(sb->xi_GP); free(sb->w_GPloc); free(sb->w_GP); free(sb->s_GP); free(sb->s_IP);
  free(sb->base_offset); free(sb->base_GP); free(sb->base_ds_GP); free(sb->base_dsAxis); free(sb->base_dsEdge);
  free(sb->nDOF_BC);
  free(sb->A_Axis); free(sb->invA_Axis); free(sb->R_Axis); free(sb->AR_Axis);
  free(sb->A_Edge); free(sb->invA_Edge); free(sb->R_Edge); free(sb->AR_Edge);
  gvec_banded_free(&sb->mass);
  gvec_interpol_free(&sb->interpol);
  gvec_bspl_free(&sb->bspl);
  memset(sb, 0, sizeof *sb);
}

int gvec_sbase_eval(const gvec_sbase *sb, double x, int deriv, double *base_x) {
  int iElem, deg = sb->deg;
  if (deriv == 0) gvec_bspl_eval_basis(&sb->bspl, x, base_x, &iElem);
  else if (deriv > deg) {
    iElem = gvec_sgrid_find_elem(sb->grid, x);
    for (int i = 0; i <= deg; i++) base_x[i] = 0.0;
  } else {
    double loc[64 * 64];
    gvec_bspl_eval_basis_and_n_derivs(&sb->bspl, x, deriv, loc, deriv + 1, &iElem);
    for (int i = 0; i <= deg; i++) base_x[i] = loc[deriv + (deriv + 1) * i];
  }
  return iElem;
}

double gvec_sbase_evalDOF_base(const gvec_sbase *sb, int iElem, const double *base_x, const double *DOFs) {
  int j = sb->base_offset[iElem - 1];
  double y = 0.0; /* SUM(DOFs(j:j+deg)*base_x) */
  for (int i = 0; i <= sb->deg; i++) y += DOFs[j - 1 + i] * base_x[i];
  return y;
}

double gvec_sbase_evalDOF_s(const gvec_sbase *sb, double x, int deriv, const double *DOFs) {
  double bx[64];
  int e = gvec_sbase_eval(sb, x, deriv, bx);
  return gvec_sbase_evalDOF_base(sb, e, bx, DOFs);
}

void gvec_sbase_evalDOF2D_s(const gvec_sbase *sb, double x, int nd, int deriv, const double *DOFs, double *y) {
  double bx[64];
  int e = gvec_sbase_eval(sb, x, deriv, bx);
  int j = sb->base_offset[e - 1], m = sb->deg + 1, nB = sb->nBase, one = 1;
  /* DGEMV('T', deg+1, nd, 1.0, DOFs(j:j+deg,:), deg+1, base_x, 1, 0.0, y, 1) on a contiguous copy, as gfortran passes it */
  double *tmp = gvec_malloc(sizeof(double) * (size_t)m * (size_t)nd);
  for (int c = 0; c < nd; c++) memcpy(tmp + (size_t)m * c, DOFs + (j - 1) + (size_t)nB * c, sizeof(double) * (size_t)m);
  double alpha = 1.0, beta = 0.0;
  dgemv_("T", &m, &nd, &alpha, tmp, &m, bx, &one, &beta, y, &one, 1);
  free(tmp);
}

void gvec_sbase_evalDOF_GP(const gvec_sbase *sb, int deriv, const double *DOFs, double *y_GP) {
  const double *B = (deriv == 0) ? sb->base_GP : (deriv == DERIV_S ? sb->base_ds_GP : NULL);
  if (!B) GVEC_ABORT(NULL, "called evalDOF_GP: deriv must be 0 or DERIV_S!");
  int deg = sb->deg, dGP = sb->degGP;
  for (int e = 1; e <= sb->grid->nElems; e++) {
    int j = sb->base_offset[e - 1], k = (e - 1) * (dGP + 1);
    for (int g = 0; g <= dGP; g++) { /* MATMUL(base(:,:,e), DOFs(j:j+deg)) */
      double s = 0.0;
      for (int i = 0; i <= deg; i++) s = fma(SB_GP(sb, B, g, i, e), DOFs[j - 1 + i], s);
      y_GP[k + g] = s;
    }
  }
}

void gvec_sbase_initDOF(const gvec_sbase *sb, const double *g_IP, double *DOFs) {
  gvec_interpol_compute(&sb->interpol, g_IP, DOFs);
}

/* MATMUL(M(1:n,1:n), r) for column-major block extracted by accessor */
static void apply_block(int n, const double *M, const double *r, double *out) {
  for (int i = 0; i < n; i++) {
    double s = 0.0;
    for (int k = 0; k < n; k++) s = fma(M[i + n * k], r[k], s);
    out[i] = s;
  }
}

void gvec_sbase_applyBCtoDOF(const gvec_sbase *sb, double *DOFs, const int BC_Type[2], const double BC_val[2]) {
  int deg = sb->deg, d1 = deg + 1, nB = sb->nBase;
  int ta = BC_Type[BC_AXIS - 1], te = BC_Type[BC_EDGE - 1];
  double R[64 * 64], AR[64 * 64], r[64], rr[64];
  if (ta == BC_TYPE_OPEN) {
  } else if (ta == BC_TYPE_DIRICHLET) {
    DOFs[0] = BC_val[BC_AXIS - 1];
  } else {
    for (int i = 1; i <= d1; i++)
      for (int j = 1; j <= d1; j++) { R[(i - 1) + d1 * (j - 1)] = SB_AX(sb, sb->R_Axis, i, j, ta); AR[(i - 1) + d1 * (j - 1)] = SB_AX(sb, sb->AR_Axis, i, j, ta); }
    apply_block(d1, R, DOFs, r);
    la_solve(d1, AR, 1, r, rr);
    memcpy(DOFs, rr, sizeof(double) * (size_t)d1);
  }
  if (te == BC_TYPE_OPEN) {
  } else if (te == BC_TYPE_DIRICHLET) {
    DOFs[nB - 1] = BC_val[BC_EDGE - 1];
  } else {
    for (int i = 0; i < d1; i++)
      for (int j = 0; j < d1; j++) {
        R[i + d1 * j] = SB_ED(sb, sb->R_Edge, nB - deg + i, nB - deg + j, te);
        AR[i + d1 * j] = SB_ED(sb, sb->AR_Edge, nB - deg + i, nB - deg + j, te);
      }
    apply_block(d1, R, DOFs + (nB - d1), r);
    la_solve(d1, AR, 1, r, rr);
    memcpy(DOFs + (nB - d1), rr, sizeof(double) * (size_t)d1);
  }
}

void gvec_sbase_applyBCtoRHS(const gvec_sbase *sb, double *RHS, const int BC_Type[2]) {
  int deg = sb->deg, d1 = deg + 1, nB = sb->nBase;
  int ta = BC_Type[BC_AXIS - 1], te = BC_Type[BC_EDGE - 1];
  double R[64 * 64], r[64];
  if (ta == BC_TYPE_OPEN) {
  } else if (ta == BC_TYPE_DIRICHLET) {
    RHS[0] = 0.0;
  } else {
    for (int i = 1; i <= d1; i++) for (int j = 1; j <= d1; j++) R[(i - 1) + d1 * (j - 1)] = SB_AX(sb, sb->R_Axis, i, j, ta);
    apply_block(d1, R, RHS, r);
    memcpy(RHS, r, sizeof(double) * (size_t)d1);
  }
  if (te == BC_TYPE_OPEN) {
  } else if (te == BC_TYPE_DIRICHLET) {
    RHS[nB - 1] = 0.0;
  } else {
    for (int i = 0; i < d1; i++) for (int j = 0; j < d1; j++) R[i + d1 * j] = SB_ED(sb, sb->R_Edge, nB - deg + i, nB - deg + j, te);
    apply_block(d1, R, RHS + (nB - d1), r);
    memcpy(RHS + (nB - d1), r, sizeof(double) * (size_t)d1);
  }
}

int gvec_sbase_same(const gvec_sbase *a, const gvec_sbase *b) {
  if (a->deg != b->deg || a->continuity != b->continuity || a->nBase != b->nBase || a->degGP != b->degGP) return 0;
  if (a->grid->nElems != b->grid->nElems || a->grid->grid_type != b->grid->grid_type) return 0;
  return 1;
}

void gvec_sbase_change_base(const gvec_sbase *sb, const gvec_sbase *old, int iterDim, int iterSize,
                            const double *old_data, double *sf_data) {
  int nBo = old->nBase, nB = sb->nBase;
  if (gvec_sbase_same(sb, old)) { memcpy(sf_data, old_data, sizeof(double) * (size_t)nBo * (size_t)iterSize); return; }
  int *el = gvec_malloc(sizeof(int) * (size_t)nB);
  double *ev = gvec_malloc(sizeof(double) * (size_t)(old->deg + 1) * (size_t)nB);
  double *gIP = gvec_malloc(sizeof(double) * (size_t)nB);
  double *col = gvec_malloc(sizeof(double) * (size_t)nBo);
  double *out = gvec_malloc(sizeof(double) * (size_t)nB);
  for (int i = 0; i < nB; i++) el[i] = gvec_sbase_eval(old, sb->s_IP[i], 0, ev + (size_t)(old->deg + 1) * i);
  for (int it = 0; it < iterSize; it++) {
    for (int k = 0; k < nBo; k++) col[k] = (iterDim == 2) ? old_data[k + (size_t)nBo * it] : old_data[it + (size_t)iterSize * k];
    for (int i = 0; i < nB; i++) gIP[i] = gvec_sbase_evalDOF_base(old, el[i], ev + (size_t)(old->deg + 1) * i, col);
    gvec_sbase_initDOF(sb, gIP, out);
    for (int k = 0; k < nB; k++) {
      if (iterDim == 2) sf_data[k + (size_t)nB * it] = out[k];
      else sf_data[it + (size_t)iterSize * k] = out[k];
    }
  }
  free(el); free(ev); free(gIP); free(col); free(out);
}
