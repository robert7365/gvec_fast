/* Mirror of fbase_f.f90 with the C port. usage: fbase_c <fdir> <cdir> */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cdump.h"
#include "fbase.h"

int main(int argc, char **argv) {
  if (argc < 3) return 2;
  const char *F = argv[1], *C = argv[2];
  int cmn[8][2] = {{3, 8}, {6, 16}, {6, 16}, {4, 15}, {4, 15}, {2, 0}, {1, 1}, {0, 3}};
  int cnyq[8][2] = {{13, 41}, {25, 65}, {25, 65}, {17, 61}, {17, 61}, {5, 3}, {3, 3}, {1, 7}};
  int cnfp[8] = {2, 2, 2, 7, 7, 1, 2, 5}, cexc[8] = {0, 0, 1, 0, 0, 0, 0, 1};
  const char *csc[8] = {"_sincos_", "_sincos_", "_sincos_", "_cos_", "_sin_", "_cos_", "_sin_", "_cos_"};
  int drv[6] = {0, 2, 3, 22, 23, 33};
  const int npt = 20, nth = 7, nze = 5;
  char nm[256];
#define N(s) (snprintf(nm, sizeof nm, "f%d_%s", ic + 1, s), nm)
  for (int ic = 0; ic < 8; ic++) {
    gvec_fbase fb, fb2;
    gvec_fbase_init(&fb, cmn[ic], cnyq[ic], cnfp[ic], csc[ic], cexc[ic]);
    int M = fb.modes, P = fb.mn_IP, mT = fb.mTotal1D, nT = 2 * fb.mn_max[1] + 1;
    long n;
    double *dofs = cdump_read(F, N("in_dofs"), &n), *yip = cdump_read(F, N("in_yip"), &n);
    double *xn = cdump_read(F, N("in_xn"), &n), *th = cdump_read(F, N("in_th"), &n), *ze = cdump_read(F, N("in_ze"), &n);
    cdump_r(C, N("in_dofs"), dofs, 2, M, 3, 0, 0); cdump_r(C, N("in_yip"), yip, 1, P, 0, 0, 0);
    cdump_r(C, N("in_xn"), xn, 2, 2, npt, 0, 0); cdump_r(C, N("in_th"), th, 1, nth, 0, 0, 0); cdump_r(C, N("in_ze"), ze, 1, nze, 0, 0, 0);
    int ints[8] = {fb.modes, fb.sin_range[0], fb.sin_range[1], fb.cos_range[0], fb.cos_range[1], fb.mn_zero_mode, fb.mTotal1D, fb.mn_IP};
    cdump_i(C, N("ints"), ints, 1, 8, 0, 0);
    cdump_i(C, N("Xmn"), fb.Xmn, 2, 2, M, 0);
    cdump_i(C, N("zero_odd_even"), fb.zero_odd_even, 1, M, 0, 0);
    cdump_r(C, N("snorm_base"), fb.snorm_base, 1, M, 0, 0, 0);
    cdump_r(C, N("x_IP"), fb.x_IP, 2, 2, P, 0, 0);
    cdump_r(C, N("thet_IP"), fb.thet_IP, 1, fb.mn_nyq[0], 0, 0, 0);
    cdump_r(C, N("zeta_IP"), fb.zeta_IP, 1, fb.mn_nyq[1], 0, 0, 0);
    double sc[2] = {fb.d_thet, fb.d_zeta};
    cdump_r(C, N("d_thet_zeta"), sc, 1, 2, 0, 0, 0);
    cdump_r(C, N("base_IP"), fb.base_IP, 2, P, M, 0, 0);
    cdump_r(C, N("base_dthet_IP"), fb.base_dthet_IP, 2, P, M, 0, 0);
    cdump_r(C, N("base_dzeta_IP"), fb.base_dzeta_IP, 2, P, M, 0, 0);
    cdump_r(C, N("base1D_IPthet"), fb.base1D_IPthet, 3, fb.mn_nyq[0], 2, mT, 0);
    cdump_r(C, N("base1D_dthet_IPthet"), fb.base1D_dthet_IPthet, 3, fb.mn_nyq[0], 2, mT, 0);
    cdump_r(C, N("base1D_IPzeta"), fb.base1D_IPzeta, 3, 2, nT, fb.mn_nyq[1], 0);
    cdump_r(C, N("base1D_dzeta_IPzeta"), fb.base1D_dzeta_IPzeta, 3, 2, nT, fb.mn_nyq[1], 0);
    double *r2 = calloc((size_t)P * 6, sizeof(double));
    for (int k = 0; k < 6; k++) gvec_fbase_evalDOF_IP(&fb, drv[k], dofs, r2 + (size_t)P * k);
    cdump_r(C, N("op_evalDOF_IP"), r2, 2, P, 6, 0, 0); free(r2);
    r2 = calloc((size_t)M * 5, sizeof(double));
    gvec_fbase_projectIPtoDOF(&fb, 0, 0.37, 0, yip, r2);
    memcpy(r2 + M, r2, sizeof(double) * M); gvec_fbase_projectIPtoDOF(&fb, 1, -1.3, 2, yip, r2 + M);
    memcpy(r2 + 2 * M, r2 + M, sizeof(double) * M); gvec_fbase_projectIPtoDOF(&fb, 1, 2.1, 3, yip, r2 + 2 * M);
    gvec_fbase_initDOF(&fb, yip, NULL, r2 + 3 * M);
    double tzs[2] = {0.1, 0.2};
    gvec_fbase_initDOF(&fb, yip, tzs, r2 + 4 * M);
    cdump_r(C, N("op_project"), r2, 2, M, 5, 0, 0); free(r2);
    double *r3 = calloc((size_t)npt * M * 6, sizeof(double));
    for (int k = 0; k < 6; k++) gvec_fbase_eval_xn(&fb, drv[k], npt, xn, r3 + (size_t)npt * M * k);
    cdump_r(C, N("op_eval_xn"), r3, 3, npt, M, 6, 0); free(r3);
    r2 = calloc((size_t)npt * 5, sizeof(double));
    for (int i = 0; i < npt; i++) {
      r2[i] = gvec_fbase_evalDOF_x(&fb, xn + 2 * i, 0, dofs + M);
      r2[i + npt] = gvec_fbase_evalDOF_x(&fb, xn + 2 * i, 2, dofs + M);
      r2[i + 2 * npt] = gvec_fbase_evalDOF_x(&fb, xn + 2 * i, 3, dofs + M);
    }
    gvec_fbase_evalDOF_xn(&fb, npt, xn, 0, dofs + 2 * M, r2 + 3 * npt);
    gvec_fbase_evalDOF_xn(&fb, npt, xn, 22, dofs + 2 * M, r2 + 4 * npt);
    cdump_r(C, N("op_evalDOF_x"), r2, 2, npt, 5, 0, 0); free(r2);
    r2 = calloc((size_t)M * npt, sizeof(double)); /* single-point evaluation */
    for (int i = 0; i < npt; i++) gvec_fbase_eval_xn(&fb, 0, 1, xn + 2 * i, r2 + (size_t)M * i);
    cdump_r(C, N("op_eval1"), r2, 2, M, npt, 0, 0); free(r2);
    r2 = calloc((size_t)nth * nze * 6, sizeof(double));
    for (int k = 0; k < 6; k++) gvec_fbase_evalDOF_xn_tens(&fb, nth, nze, th, ze, drv[k], dofs + 2 * M, r2 + (size_t)nth * nze * k);
    cdump_r(C, N("op_evalDOF_xn_tens"), r2, 2, nth * nze, 6, 0, 0); free(r2);
    int mn2[2] = {cmn[ic][0] + 1, cmn[ic][1] + 2}, nq2[2] = {2 * cmn[ic][0] + 3, 2 * cmn[ic][1] + 5};
    gvec_fbase_init(&fb2, mn2, nq2, cnfp[ic], "_sincos_", cexc[ic]);
    int M2 = fb2.modes;
    double *d2 = calloc((size_t)M2 * 3, sizeof(double)), *d3 = calloc((size_t)M2 * 3, sizeof(double)), *dt = malloc(sizeof(double) * M * 3);
    gvec_fbase_change_base(&fb2, &fb, 2, 3, dofs, d2);
    for (int i = 0; i < M; i++) for (int j = 0; j < 3; j++) dt[j + 3 * i] = dofs[i + M * j];
    gvec_fbase_change_base(&fb2, &fb, 1, 3, dt, d3);
    cdump_r(C, N("op_change_base2"), d2, 2, M2, 3, 0, 0);
    cdump_r(C, N("op_change_base1"), d3, 2, 3, M2, 0, 0);
    free(d2); free(d3); free(dt);
    gvec_fbase_free(&fb2);
    free(dofs); free(yip); free(xn); free(th); free(ze);
    gvec_fbase_free(&fb);
  }
  /* tensor-product base */
  gvec_sgrid grid, grid2;
  gvec_base bs, bs2;
  gvec_sgrid_init(&grid, 3, 0, NULL);
  int mn[2] = {6, 16}, nq[2] = {25, 65};
  gvec_base_init(&bs, 5, 4, &grid, 7, mn, nq, 2, "_sincos_", 0);
  long n;
  double *bd = cdump_read(F, "b_in_dofs", &n), *bpt = cdump_read(F, "b_in_pt", &n);
  int nB = bs.s.nBase, M = bs.f.modes, P = bs.f.mn_IP, G = bs.s.nGP;
  cdump_r(C, "b_in_dofs", bd, 2, nB, M, 0, 0);
  cdump_r(C, "b_in_pt", bpt, 2, 3, npt, 0, 0);
  int dd[5][2] = {{0, 0}, {1, 0}, {0, 2}, {0, 3}, {1, 3}};
  double *by = malloc(sizeof(double) * (size_t)P * G), *by2 = malloc(sizeof(double) * (size_t)P * G), *by3 = malloc(sizeof(double) * (size_t)P * G);
  for (int k = 0; k < 5; k++) {
    char nm2[32];
    snprintf(nm2, sizeof nm2, "b_evalDOF%d", k + 1);
    gvec_base_evalDOF(&bs, dd[k], bd, by);
    cdump_r(C, nm2, by, 2, P, G, 0, 0);
  }
  gvec_base_evalDOF_all(&bs, bd, by, by2, by3);
  cdump_r(C, "b_all_y", by, 2, P, G, 0, 0); cdump_r(C, "b_all_dt", by2, 2, P, G, 0, 0); cdump_r(C, "b_all_dz", by3, 2, P, G, 0, 0);
  double bx[20 * 4];
  for (int i = 0; i < npt; i++)
    for (int k = 0; k < 4; k++) bx[i + npt * k] = gvec_base_evalDOF_x(&bs, bpt + 3 * i, dd[k], bd);
  cdump_r(C, "b_evalDOF_x", bx, 2, npt, 4, 0, 0);
  gvec_sgrid_init(&grid2, 4, 1, NULL);
  int mnb[2] = {7, 17}, nqb[2] = {29, 71};
  gvec_base_init(&bs2, 5, 4, &grid2, 7, mnb, nqb, 2, "_sincos_", 0);
  double *bc = malloc(sizeof(double) * (size_t)bs2.s.nBase * bs2.f.modes);
  gvec_base_change_base(&bs2, &bs, bd, bc);
  cdump_r(C, "b_change_base", bc, 2, bs2.s.nBase, bs2.f.modes, 0, 0);
  printf("fbase_c done\n");
  return 0;
}
