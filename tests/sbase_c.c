/* Mirror of sbase_f.f90 with the C port. Reads the inputs dumped by the Fortran driver from <fdir>,
 * writes the same dumps to <cdir>. usage: sbase_c <fdir> <cdir> */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cdump.h"
#include "sbase.h"

int main(int argc, char **argv) {
  if (argc < 3) return 2;
  const char *F = argv[1], *C = argv[2];
  int cfg[8][4] = {{2, 0, 5, 7}, {5, 0, 5, 7}, {7, 1, 3, 5}, {4, 2, 4, 6}, {6, 3, 5, 7}, {3, 4, 2, 4}, {3, 0, 1, 2}, {1, 0, 5, 7}};
  char nm[256];
#define N(s) (snprintf(nm, sizeof nm, "c%d_%s", ic + 1, s), nm)
  for (int ic = 0; ic < 8; ic++) {
    gvec_sgrid grid, grid2;
    gvec_sbase sb, sb2;
    gvec_sgrid_init(&grid, cfg[ic][0], cfg[ic][1], NULL);
    gvec_sbase_init(&sb, cfg[ic][2], cfg[ic][2] - 1, &grid, cfg[ic][3]);
    int nB = sb.nBase, deg = sb.deg, d1 = deg + 1, nE = grid.nElems, nGP = sb.nGP, dGP1 = sb.degGP + 1;
    long nx, nd, ng;
    double *xs = cdump_read(F, N("in_xs"), &nx);
    double *dofs = cdump_read(F, N("in_dofs"), &nd);
    double *gIP = cdump_read(F, N("in_gIP"), &ng);
    cdump_r(C, N("in_xs"), xs, 1, nx, 0, 0, 0);
    cdump_r(C, N("in_dofs"), dofs, 2, nB, 3, 0, 0);
    cdump_r(C, N("in_gIP"), gIP, 1, nB, 0, 0, 0);
    cdump_r(C, N("sp"), grid.sp, 1, nE + 1, 0, 0, 0);
    cdump_r(C, N("ds"), grid.ds, 1, nE, 0, 0, 0);
    cdump_r(C, N("xi_GP"), sb.xi_GP, 1, dGP1, 0, 0, 0);
    cdump_r(C, N("w_GPloc"), sb.w_GPloc, 1, dGP1, 0, 0, 0);
    cdump_r(C, N("w_GP"), sb.w_GP, 1, nGP, 0, 0, 0);
    cdump_r(C, N("s_GP"), sb.s_GP, 1, nGP, 0, 0, 0);
    cdump_r(C, N("s_IP"), sb.s_IP, 1, nB, 0, 0, 0);
    cdump_i(C, N("base_offset"), sb.base_offset, 1, nE, 0, 0);
    cdump_r(C, N("base_GP"), sb.base_GP, 3, dGP1, d1, nE, 0);
    cdump_r(C, N("base_ds_GP"), sb.base_ds_GP, 3, dGP1, d1, nE, 0);
    cdump_r(C, N("base_dsAxis"), sb.base_dsAxis, 2, d1, d1, 0, 0);
    cdump_r(C, N("base_dsEdge"), sb.base_dsEdge, 2, d1, d1, 0, 0);
    cdump_i(C, N("nDOF_BC"), sb.nDOF_BC, 1, deg + 1 + NBC_TYPES + 1, 0, 0);
    int nbc_all = deg + 1 + NBC_TYPES + 1;
    cdump_r(C, N("A_Axis"), sb.A_Axis, 3, d1, d1, nbc_all, 0);
    cdump_r(C, N("invA_Axis"), sb.invA_Axis, 3, d1, d1, nbc_all, 0);
    cdump_r(C, N("R_Axis"), sb.R_Axis, 3, d1, d1, nbc_all, 0);
    cdump_r(C, N("A_Edge"), sb.A_Edge, 3, d1, d1, NBC_TYPES, 0);
    cdump_r(C, N("invA_Edge"), sb.invA_Edge, 3, d1, d1, NBC_TYPES, 0);
    cdump_r(C, N("R_Edge"), sb.R_Edge, 3, d1, d1, NBC_TYPES, 0);
    cdump_r(C, N("AR_Axis_m"), sb.AR_Axis, 3, d1, d1, deg + 2, 0);                          /* ibc -(deg+1)..0 */
    cdump_r(C, N("AR_Axis_t"), sb.AR_Axis + (size_t)d1 * d1 * (deg + 1 + 2), 3, d1, d1, 5, 0); /* ibc 2..6 */
    cdump_r(C, N("AR_Edge_t"), sb.AR_Edge + (size_t)d1 * d1 * 1, 3, d1, d1, 5, 0);             /* ibc 2..6 */
    cdump_r(C, N("mass_q"), sb.mass.q, 2, sb.mass.ldab, nB, 0, 0);
    cdump_i(C, N("mass_ipiv"), sb.mass.ipiv, 1, nB, 0, 0);
    /* operations */
    double *bx = calloc((size_t)d1 * nx * (deg + 2), sizeof(double));
    int *iel = calloc((size_t)nx * (deg + 2), sizeof(int));
    double *y = calloc((size_t)nx * d1, sizeof(double));
    double *y3 = calloc((size_t)3 * nx * 3, sizeof(double));
    double *yGP = calloc((size_t)nGP * 2, sizeof(double));
    int *fe = calloc((size_t)nx, sizeof(int));
    for (int k = 0; k <= deg + 1; k++)
      for (long i = 0; i < nx; i++) iel[i + nx * k] = gvec_sbase_eval(&sb, xs[i], k, bx + (size_t)d1 * (i + nx * k));
    for (int k = 0; k <= deg; k++)
      for (long i = 0; i < nx; i++) y[i + nx * k] = gvec_sbase_evalDOF_s(&sb, xs[i], k, dofs);
    for (int k = 0; k <= (deg < 2 ? deg : 2); k++)
      for (long i = 0; i < nx; i++) gvec_sbase_evalDOF2D_s(&sb, xs[i], 3, k, dofs, y3 + 3 * (i + nx * k));
    gvec_sbase_evalDOF_GP(&sb, 0, dofs, yGP);
    gvec_sbase_evalDOF_GP(&sb, 1, dofs, yGP + nGP);
    for (long i = 0; i < nx; i++) fe[i] = gvec_sgrid_find_elem(&grid, xs[i]);
    cdump_r(C, N("op_eval"), bx, 3, d1, nx, deg + 2, 0);
    cdump_i(C, N("op_eval_iElem"), iel, 2, nx, deg + 2, 0);
    cdump_r(C, N("op_evalDOF_s"), y, 2, nx, d1, 0, 0);
    cdump_r(C, N("op_evalDOF2D_s"), y3, 3, 3, nx, 3, 0);
    cdump_r(C, N("op_evalDOF_GP"), yGP, 2, nGP, 2, 0, 0);
    cdump_i(C, N("op_find_elem"), fe, 1, nx, 0, 0);
    double *idof = malloc(sizeof(double) * nB);
    gvec_sbase_initDOF(&sb, gIP, idof);
    cdump_r(C, N("op_initDOF"), idof, 1, nB, 0, 0, 0);
    int nbc = 6 + deg + 2, axl[80], edl[6] = {1, 2, 3, 4, 5, 6};
    for (int i = 0; i < 6; i++) axl[i] = i + 1;
    for (int i = 0; i <= deg + 1; i++) axl[6 + i] = -i;
    double *res = malloc(sizeof(double) * (size_t)nB * nbc * 6), *d2 = malloc(sizeof(double) * (size_t)nB * nbc * 6);
    int np = 0;
    for (int ia = 0; ia < nbc; ia++)
      for (int ie = 0; ie < 6; ie++, np++) {
        int bct[2] = {axl[ia], edl[ie]};
        double bcv[2] = {0.3, -0.7};
        memcpy(res + (size_t)nB * np, dofs, sizeof(double) * nB);
        gvec_sbase_applyBCtoDOF(&sb, res + (size_t)nB * np, bct, bcv);
        memcpy(d2 + (size_t)nB * np, dofs + nB, sizeof(double) * nB);
        gvec_sbase_applyBCtoRHS(&sb, d2 + (size_t)nB * np, bct);
      }
    cdump_r(C, N("op_applyBCtoDOF"), res, 2, nB, np, 0, 0);
    cdump_r(C, N("op_applyBCtoRHS"), d2, 2, nB, np, 0, 0);
    /* change of base */
    gvec_sgrid_init(&grid2, cfg[ic][0] + 1, 0, NULL);
    gvec_sbase_init(&sb2, deg, deg - 1, &grid2, cfg[ic][3]);
    int nB2 = sb2.nBase;
    double *c2 = malloc(sizeof(double) * (size_t)nB2 * 3), *c2t = malloc(sizeof(double) * (size_t)nB2 * 3);
    gvec_sbase_change_base(&sb2, &sb, 2, 3, dofs, c2);
    cdump_r(C, N("op_change_base2"), c2, 2, nB2, 3, 0, 0);
    for (int i = 0; i < nB2; i++) for (int j = 0; j < 3; j++) c2t[j + 3 * i] = c2[i + nB2 * j]; /* TRANSPOSE */
    double *c1 = malloc(sizeof(double) * (size_t)nB * 3);
    gvec_sbase_change_base(&sb, &sb2, 1, 3, c2t, c1);
    cdump_r(C, N("op_change_base1"), c1, 2, 3, nB, 0, 0);
    gvec_sbase_free(&sb2); gvec_sgrid_free(&grid2);
    free(c1); free(c2); free(c2t);
    free(xs); free(dofs); free(gIP); free(bx); free(iel); free(y); free(y3); free(yGP); free(fe); free(idof); free(res); free(d2);
    gvec_sbase_free(&sb); gvec_sgrid_free(&grid);
  }
  printf("sbase_c: 8 configurations dumped\n");
  return 0;
}
