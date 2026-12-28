#ifndef GVEC_MHD3D_H
#define GVEC_MHD3D_H
/* MHD3D functional of GVEC v1.5.1: state of MODgvec_MHD3D_Vars and MODgvec_MHD3D_EvalFunc in one struct
 * (src/functionals/mhd3d/mhd3d.F90, mhd3d_vars.F90, mhd3d_evalfunc.F90). Serial (no MPI): modes_str=1,
 * modes_end=modes, nGP_str=1, nGP_end=nGP. 2-D arrays at the integration points are (mn_IP, nGP), column-major. */
#include "bff.h"
#include "fbase.h"
#include "hmap.h"
#include "profiles.h"
#include "sol_var.h"

enum { BLEND_LEGACY = 0, BLEND_COSM = 1 };

typedef struct {
  /* ---------------- MHD3D_Vars */
  gvec_sgrid sgrid;
  gvec_base X1_base, X2_base, LA_base;
  int nDOF_X1, nDOF_X2, nDOF_LA;
  int *X1_BC_type, *X2_BC_type, *LA_BC_type; /* (2, modes): [0 + 2*iMode] = axis, [1 + 2*iMode] = edge */
  gvec_hmap hmap;
  gvec_hmap_aux *hmap_auxvar;                 /* (mn_nyq(2)) at X1_base%f%zeta_IP */
  int which_init, which_hmap, init_fromBConly, init_with_profile_pressure, init_with_profile_iota;
  int init_average_axis, boundary_perturb, boundary_perturb_type, init_BC, getBoundaryFromFile, init_LA;
  int PrecondType, MinimizerType, maxIter, outputIter, logIter, nlogScreen, DoCheckDistance, DoCheckAxis;
  double boundary_perturb_depth, average_axis_move[2], minimize_tol, start_dt, dW_allowed;
  double Phi_edge, mu_0, gamm, sgammM1;
  double *X1_b, *X2_b, *LA_b, *X1_a, *X2_a, *X1pert_b, *X2pert_b;
  int has_bff;
  gvec_bff BFF;
  gvec_profile iota_profile, pres_profile, Phi_profile, chi_profile;
  /* ---------------- MHD3D_EvalFunc */
  int nElems, nGP, degGP, mn_IP;
  double dthet_dzeta;
  double *s_GP, *w_GP, *zeta_IP;
  double *pres_GP, *chiPrime_GP, *phiPrime_GP, *phiPrime2_GP;
  /* (mn_IP, nGP) */
  double *X1_IP_GP, *X2_IP_GP, *J_h, *J_p, *sJ_h, *sJ_p, *detJ, *sdetJ;
  double *dX1_ds, *dX2_ds, *dX1_dthet, *dX2_dthet, *dLA_dthet, *dX1_dzeta, *dX2_dzeta, *dLA_dzeta;
  double *b_thet, *b_zeta, *sJ_bcov_thet, *sJ_bcov_zeta, *bbcov_sJ;
  double *g_tt, *g_tz, *g_zz, *g_t1, *g_t2, *g_z1, *g_z2;
  double *Jh_dq1, *Jh_dq2, *gtt_dq1, *gtt_dq2, *gtz_dq1, *gtz_dq2, *gzz_dq1, *gzz_dq2, *Gh11, *Gh22;
  /* preconditioner: D_buf(nGP,13), columns DX1_tt,DX1_tz,DX1_zz,DX1,DX1_ss,DX2_tt,..,DX2_ss,DLA_tt,DLA_tz,DLA_zz */
  double *D_buf;
  gvec_banded *precond_X1, *precond_X2, *precond_LA; /* [modes] */
  /* GPU path (gvec_gpu.h, GVEC_GPU=1): gpu_aux_dev = 1 while the grid arrays of the last eval_aux are on the device;
   * gpu_host_stale = 1 while the host copies above (X1_IP_GP ... bbcov_sJ) are older than the device ones;
   * gpu_frame (25, nyq2): the map frame per zeta packed for the device */
  int gpu_aux_dev, gpu_host_stale;
  double *gpu_frame;
} gvec_mhd3d;

/* mhd3d.c */
void gvec_mhd3d_init(gvec_mhd3d *m);                    /* InitMHD3D (without the minimizer) */
void gvec_mhd3d_init_solution(gvec_mhd3d *m, gvec_solvar *U, int which_init_in); /* InitSolution */
void gvec_mhd3d_init_LA_from_solution(gvec_mhd3d *m, gvec_solvar *U);         /* Init_LA_from_Solution */
void gvec_mhd3d_add_boundary_perturbation(gvec_mhd3d *m, gvec_solvar *U);
void gvec_mhd3d_free(gvec_mhd3d *m);

/* mhd3d_evalfunc.c */
void gvec_mhd3d_evalfunc_init(gvec_mhd3d *m);           /* InitializeMHD3D_EvalFunc */
void gvec_mhd3d_init_profiles_GP(gvec_mhd3d *m);        /* InitProfilesGP */
void gvec_mhd3d_eval_aux(gvec_mhd3d *m, const gvec_solvar *U, int *JacCheck);
double gvec_mhd3d_eval_energy(gvec_mhd3d *m, const gvec_solvar *U, int callEvalAux, int *JacCheck);
void gvec_mhd3d_eval_force(gvec_mhd3d *m, const gvec_solvar *U, int callEvalAux, int *JacCheck, gvec_solvar *F);
void gvec_mhd3d_eval_totals(gvec_mhd3d *m, const gvec_solvar *U, double *vol, double *surfAvg);
void gvec_mhd3d_build_precond(gvec_mhd3d *m);
void gvec_mhd3d_evalfunc_free(gvec_mhd3d *m);

#endif
