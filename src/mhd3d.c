/* Port of the initialisation part of MODgvec_MHD3D (src/functionals/mhd3d/mhd3d.F90, v1.5.1), serial, which_init=0.
 * The parameters are read in the Fortran order, so that the parameter table on screen is the same. */
#include "mhd3d.h"
#include "ffmt.h"
#include "gvec_util.h"
#include "lambda_solve.h"
#include "readin.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double PI_ = 3.14159265358979323846264338327950288;

static int gint(const char *key, int prop) { return readin_getint(key, &prop, 0); }
static int gint_req(const char *key) { return readin_getint(key, NULL, 0); }
static double greal(const char *key, double prop) { return readin_getreal(key, &prop, 0); }
static int glog(const char *key, int prop) { return readin_getlogical(key, &prop, 0); }
/* GETSTR into CHARACTER(LEN=len), trailing blanks removed */
static void gstr(const char *key, const char *prop, int len, char *out) {
  char *s = readin_getstr(key, prop);
  int n = (int)strlen(s);
  if (n > len) n = len;
  memcpy(out, s, (size_t)n);
  out[n] = '\0';
  while (n > 0 && out[n - 1] == ' ') out[--n] = '\0';
  free(s);
}

/* get_iMode: varname(m;n/nfp) without blanks, GETREAL with proposal 0, quiet on default */
static double get_iMode(const char *varname, int m, int n, int nfp) {
  char key[128];
  snprintf(key, sizeof key, "%s(%d;%d)", varname, m, n / nfp);
  double z = 0.0;
  return readin_getreal(key, &z, 1);
}

static void read_modes(const gvec_fbase *f, const char *sinname, const char *cosname, double *out) {
  for (int i = f->sin_range[0]; i < f->sin_range[1]; i++) out[i] = get_iMode(sinname, f->Xmn[2 * i], f->Xmn[2 * i + 1], f->nfp);
  for (int i = f->cos_range[0]; i < f->cos_range[1]; i++) out[i] = get_iMode(cosname, f->Xmn[2 * i], f->Xmn[2 * i + 1], f->nfp);
}

static void set_bc_types(gvec_mhd3d *m, const gvec_base *b, const int BCtype_axis[5], int edge, int warn1elem, const char *nm,
                         int **out) {
  const gvec_fbase *f = &b->f;
  int *bc = gvec_malloc(sizeof(int) * 2 * (size_t)f->modes);
  for (int i = 0; i < f->modes; i++) {
    bc[1 + 2 * i] = edge;
    bc[2 * i] = BCtype_axis[f->zero_odd_even[i]];
    if (bc[2 * i] == 0) {
      int mm = f->Xmn[2 * i], d1 = b->s.deg + 1;
      bc[2 * i] = -1 * (d1 < mm ? d1 : mm);
      if (warn1elem && m->nElems == 1 && mm > b->s.deg && f->Xmn[2 * i + 1] == 0) {
        char a[8];
        fprintf(gvec_out, "    WARNING, 1-element spline with BC for m>deg, will ZERO edge coeff. %s_b(m=%s,n=-n_max,n_max)! (use 2elems instead)\n",
                nm, ffmt_I(a, 4, mm));
      }
    }
  }
  *out = bc;
}

void gvec_mhd3d_init(gvec_mhd3d *m) {
  memset(m, 0, sizeof *m);
  gvec_enter_subregion("init-MHD3D");
  fprintf(gvec_out, "INIT MHD3D ...\n");
  m->which_init = gint("whichInitEquilibrium", 0);
  if (m->which_init == 1) GVEC_ABORT("NotImplementedError", "whichInitEquilibrium=1 (VMEC) is not ported");
  m->MinimizerType = gint("MinimizerType", 10);
  m->PrecondType = gint("PrecondType", 1);
  m->dW_allowed = greal("dW_allowed", 1.0e-10);
  m->maxIter = gint("maxIter", 5000);
  m->outputIter = gint("outputIter", m->maxIter);
  m->logIter = gint("logIter", m->maxIter);
  m->nlogScreen = gint("nLogScreen", 1);
  m->minimize_tol = greal("minimize_tol", 1.0e-12);
  m->start_dt = greal("start_dt", 0.1);
  m->DoCheckDistance = glog("doCheckDistance", 0);
  m->DoCheckAxis = glog("doCheckAxis", 1);
  int fac_nyq = gint("fac_nyq", 4);
  double TWOPI = 2.0 * PI_;
  m->mu_0 = 2.0e-07 * TWOPI;
  m->gamm = 0.0;
  m->sgammM1 = 1.0 / (m->gamm - 1.0);
  m->init_LA = glog("init_LA", 1);
  /* which_init = 0 */
  m->init_fromBConly = 1;
  m->init_BC = 2;
  m->which_hmap = gint("which_hmap", 1);
  gvec_hmap_new(&m->hmap, m->which_hmap);
  int nfp_loc = (m->hmap.nfp != -1) ? m->hmap.nfp : gint_req("nfp");
  m->Phi_edge = greal("PHIEDGE", 1.0);
  m->Phi_edge = m->Phi_edge / TWOPI;
  gvec_profile_from_params(&m->iota_profile, "iota");
  gvec_profile_from_params(&m->pres_profile, "pres");
  double pc[2] = {0.0, m->Phi_edge};
  gvec_profile_poly_init(&m->Phi_profile, 2, pc);
  gvec_profile_antiderivative(&m->iota_profile, &m->chi_profile);
  for (int i = 0; i < m->chi_profile.n_coefs; i++) m->chi_profile.coefs[i] = m->chi_profile.coefs[i] * m->Phi_edge;

  int proposal_mn_max[2] = {2, 0};
  char pX1[9] = "_cos_", pX2[9] = "_sin_", pLA[9] = "_sin_";
  double scale_minor_radius = 1.0;
  m->getBoundaryFromFile = gint("getBoundaryFromFile", -1);
  if (m->getBoundaryFromFile == 1) {
    char fn[256];
    gstr("boundary_filename", NULL, 255, fn);
    scale_minor_radius = greal("scale_minor_radius", 1.0);
    gvec_bff_new(&m->BFF, fn);
    m->has_bff = 1;
    if (nfp_loc != m->BFF.nfp) {
      char a[8];
      fprintf(gvec_out, "      INFO: changed to boundary file NFP= %s\n", ffmt_I(a, 4, m->BFF.nfp));
    }
    nfp_loc = m->BFF.nfp;
    proposal_mn_max[0] = m->BFF.m_max;
    proposal_mn_max[1] = m->BFF.n_max;
    if (m->BFF.lasym == 1) { strcpy(pX1, "_sincos_"); strcpy(pX2, "_sincos_"); strcpy(pLA, "_sincos_"); }
  } else if (m->getBoundaryFromFile != -1) {
    /* Fortran: SELECT CASE without default, nothing happens */
  }

  gvec_enter_subregion("discretization");
  int X1X2_deg = gint_req("X1X2_deg");
  int X1X2_cont = gint("X1X2_continuity", X1X2_deg - 1);
  int X1_mn_max[2], X2_mn_max[2], LA_mn_max[2];
  readin_getintarray("X1_mn_max", 2, proposal_mn_max, 2, 0, X1_mn_max);
  readin_getintarray("X2_mn_max", 2, proposal_mn_max, 2, 0, X2_mn_max);
  char X1_sc[9], X2_sc[9], LA_sc[9];
  gstr("X1_sin_cos", pX1, 8, X1_sc);
  gstr("X2_sin_cos", pX2, 8, X2_sc);
  int LA_deg = gint_req("LA_deg");
  int LA_cont = gint("LA_continuity", LA_deg - 1);
  readin_getintarray("LA_mn_max", 2, proposal_mn_max, 2, 0, LA_mn_max);
  gstr("LA_sin_cos", pLA, 8, LA_sc);
  int mn_nyq[2];
  int m1 = X1_mn_max[0] > X2_mn_max[0] ? X1_mn_max[0] : X2_mn_max[0];
  if (LA_mn_max[0] > m1) m1 = LA_mn_max[0];
  int n1 = X1_mn_max[1] > X2_mn_max[1] ? X1_mn_max[1] : X2_mn_max[1];
  if (LA_mn_max[1] > n1) n1 = LA_mn_max[1];
  if (fac_nyq == -1) {
    fac_nyq = 2;
    int mn_nyq_min[2] = {1 + fac_nyq * m1, 1 + fac_nyq * (n1 + m->hmap.n_max)};
    readin_getintarray("mn_nyq", 2, NULL, 0, 0, mn_nyq);
    char a[8];
    if (mn_nyq[0] < mn_nyq_min[0]) fprintf(gvec_out, "WARNING: mn_nyq(1) too small, should be >= %s\n", ffmt_I(a, 6, mn_nyq_min[0]));
    if (mn_nyq[1] < mn_nyq_min[1]) fprintf(gvec_out, "WARNING: mn_nyq(2) too small, should be >= %s\n", ffmt_I(a, 6, mn_nyq_min[1]));
  } else {
    mn_nyq[0] = 1 + fac_nyq * m1;
    mn_nyq[1] = 1 + fac_nyq * (n1 + m->hmap.n_max);
  }
  {
    char a[8], b[8], c[8], d[8];
    fprintf(gvec_out, "\n    fac_nyq = %s hmap%%n_max = %s  ==> interpolation points mn_nyq=( %s , %s )\n\n", ffmt_I(a, 4, fac_nyq),
            ffmt_I(b, 4, m->hmap.n_max), ffmt_I(c, 6, mn_nyq[0]), ffmt_I(d, 6, mn_nyq[1]));
  }
  int grid_type = gint("sgrid_grid_type", 0);
  int degGP = gint("degGP", (X1X2_deg > LA_deg ? X1X2_deg : LA_deg) + 2);
  if (grid_type != GRID_TYPE_CUSTOM) {
    int nElems = gint_req("sgrid_nElems");
    gvec_sgrid_init(&m->sgrid, nElems, grid_type, NULL);
  } else {
    int n_rho;
    double *rho = readin_getrealalloc("sgrid_rho", &n_rho, NULL, 0, 0);
    gvec_sgrid_init(&m->sgrid, n_rho - 1, grid_type, rho);
    free(rho);
  }
  m->nElems = m->sgrid.nElems;
  gvec_base_init(&m->X1_base, X1X2_deg, X1X2_cont, &m->sgrid, degGP, X1_mn_max, mn_nyq, nfp_loc, X1_sc, 0);
  gvec_base_init(&m->X2_base, X1X2_deg, X1X2_cont, &m->sgrid, degGP, X2_mn_max, mn_nyq, nfp_loc, X2_sc, 0);
  gvec_base_init(&m->LA_base, LA_deg, LA_cont, &m->sgrid, degGP, LA_mn_max, mn_nyq, nfp_loc, LA_sc, 1);
  int nz = m->X1_base.f.mn_nyq[1];
  m->hmap_auxvar = gvec_malloc(sizeof(gvec_hmap_aux) * (size_t)nz);
  gvec_hmap_new_auxvar(&m->hmap, nz, m->X1_base.f.zeta_IP, 0, m->hmap_auxvar);
  m->nDOF_X1 = m->X1_base.s.nBase * m->X1_base.f.modes;
  m->nDOF_X2 = m->X2_base.s.nBase * m->X2_base.f.modes;
  m->nDOF_LA = m->LA_base.s.nBase * m->LA_base.f.modes;
  int X1X2_BCa[5], LA_BCa[5];
  X1X2_BCa[MN_ZERO] = gint("X1X2_BCtype_axis_mn_zero", 0);
  X1X2_BCa[M_ZERO] = gint("X1X2_BCtype_axis_m_zero", 0);
  X1X2_BCa[M_ODD_FIRST] = gint("X1X2_BCtype_axis_m_odd_first", 0);
  X1X2_BCa[M_ODD] = gint("X1X2_BCtype_axis_m_odd", 0);
  X1X2_BCa[M_EVEN] = gint("X1X2_BCtype_axis_m_even", 0);
  set_bc_types(m, &m->X1_base, X1X2_BCa, BC_TYPE_DIRICHLET, 1, "X1", &m->X1_BC_type);
  set_bc_types(m, &m->X2_base, X1X2_BCa, BC_TYPE_DIRICHLET, 1, "X2", &m->X2_BC_type);
  LA_BCa[MN_ZERO] = gint("LA_BCtype_axis_mn_zero", 0);
  LA_BCa[M_ZERO] = gint("LA_BCtype_axis_m_zero", 0);
  LA_BCa[M_ODD_FIRST] = gint("LA_BCtype_axis_m_odd_first", 0);
  LA_BCa[M_ODD] = gint("LA_BCtype_axis_m_odd", 0);
  LA_BCa[M_EVEN] = gint("LA_BCtype_axis_m_even", 0);
  set_bc_types(m, &m->LA_base, LA_BCa, BC_TYPE_OPEN, 0, "LA", &m->LA_BC_type);
  gvec_exit_subregion("discretization");

  gvec_enter_subregion("boundary");
  m->init_average_axis = glog("init_average_axis", 0);
  if (m->init_average_axis) {
    m->average_axis_move[0] = greal("average_axis_move_X1", 0.0);
    m->average_axis_move[1] = greal("average_axis_move_X2", 0.0);
  }
  const gvec_fbase *f1 = &m->X1_base.f, *f2 = &m->X2_base.f;
  m->X1_b = gvec_calloc((size_t)f1->modes, sizeof(double));
  m->X2_b = gvec_calloc((size_t)f2->modes, sizeof(double));
  m->LA_b = gvec_calloc((size_t)m->LA_base.f.modes, sizeof(double));
  m->X1_a = gvec_calloc((size_t)f1->modes, sizeof(double));
  m->X2_a = gvec_calloc((size_t)f2->modes, sizeof(double));
  if (m->init_BC == 0 || m->init_BC == 2) {
    fprintf(gvec_out, "    ... read axis data for X1:\n");
    read_modes(f1, "X1_a_sin", "X1_a_cos", m->X1_a);
    fprintf(gvec_out, "    ... read axis data for X2:\n");
    read_modes(f2, "X2_a_sin", "X2_a_cos", m->X2_a);
  }
  if (m->getBoundaryFromFile == -1) {
    if (m->init_BC == 1 || m->init_BC == 2) {
      fprintf(gvec_out, "    ... read edge boundary data for X1:\n");
      read_modes(f1, "X1_b_sin", "X1_b_cos", m->X1_b);
      fprintf(gvec_out, "    ... read edge boundary data for X2:\n");
      read_modes(f2, "X2_b_sin", "X2_b_cos", m->X2_b);
    }
  } else {
    gvec_bff_convert_to_modes(&m->BFF, f1, f2, m->X1_b, m->X2_b, scale_minor_radius);
  }
  m->boundary_perturb = glog("boundary_perturb", 0);
  char bpt[9];
  gstr("boundary_perturb_type", "legacy", 8, bpt);
  if (!strcmp(bpt, "legacy")) m->boundary_perturb_type = BLEND_LEGACY;
  else if (!strcmp(bpt, "cosm")) m->boundary_perturb_type = BLEND_COSM;
  else {
    long ii = m->boundary_perturb_type;
    gvec_abort_at(__FILE__, __LINE__, "InvalidParameterError", &ii, NULL, "boundary_perturb_type must be \"legacy\" or \"cosm\", found %s", bpt);
  }
  m->boundary_perturb_depth = greal("boundary_perturb_depth", 0.6);
  if (m->boundary_perturb) {
    m->X1pert_b = gvec_calloc((size_t)f1->modes, sizeof(double));
    m->X2pert_b = gvec_calloc((size_t)f2->modes, sizeof(double));
    fprintf(gvec_out, "    ... read data for X1pert:\n");
    read_modes(f1, "X1pert_b_sin", "X1pert_b_cos", m->X1pert_b);
    fprintf(gvec_out, "    ... read data for X2pert:\n");
    read_modes(f2, "X2pert_b_sin", "X2pert_b_cos", m->X2pert_b);
  }
  gvec_exit_subregion("boundary");
  /* the minimizer is created by the caller (gvec_minimizer_new) between here and InitializeMHD3D_EvalFunc */
}

/* InitAverageAxis: axis = centroid of the boundary curve in every poloidal plane */
static void init_average_axis(gvec_mhd3d *m) {
  const gvec_fbase *f1 = &m->X1_base.f, *f2 = &m->X2_base.f;
  int m_nyq = f1->mn_nyq[0], n_nyq = f1->mn_nyq[1];
  double *X1i = gvec_malloc(sizeof(double) * (size_t)f1->mn_IP), *X2i = gvec_malloc(sizeof(double) * (size_t)f2->mn_IP);
  gvec_fbase_evalDOF_IP(f1, 0, m->X1_b, X1i);
  gvec_fbase_evalDOF_IP(f2, 0, m->X2_b, X2i);
#define B1(i, n) X1i[((i) - 1) + (size_t)m_nyq * ((n) - 1)]
#define B2(i, n) X2i[((i) - 1) + (size_t)m_nyq * ((n) - 1)]
  for (int in = 1; in <= n_nyq; in++) {
    double dl = B1(m_nyq, in) * B2(1, in) - B1(1, in) * B2(m_nyq, in);
    double lint = dl;
    double x1int = (B1(m_nyq, in) + B1(1, in)) * dl;
    double x2int = (B2(m_nyq, in) + B2(1, in)) * dl;
    for (int im = 2; im <= m_nyq; im++) {
      dl = B1(im - 1, in) * B2(im, in) - B1(im, in) * B2(im - 1, in);
      lint = lint + dl;
      x1int = x1int + (B1(im - 1, in) + B1(im, in)) * dl;
      x2int = x2int + (B2(im - 1, in) + B2(im, in)) * dl;
    }
    double c1 = x1int / (3.0 * lint) + m->average_axis_move[0], c2 = x2int / (3.0 * lint) + m->average_axis_move[1];
    for (int im = 1; im <= m_nyq; im++) { B1(im, in) = c1; B2(im, in) = c2; }
  }
#undef B1
#undef B2
  gvec_fbase_initDOF(f1, X1i, NULL, m->X1_a);
  gvec_fbase_initDOF(f2, X2i, NULL, m->X2_a);
  free(X1i); free(X2i);
}

/* radial interpolation between axis and edge values (init_fromBConly) */
static void interp_axis_edge(const gvec_base *b, const double *Xa, const double *Xb, double *gIP) {
  const gvec_sbase *s = &b->s;
  const gvec_fbase *f = &b->f;
  int nB = s->nBase;
  for (int im = 0; im < f->modes; im++) {
    double *g = gIP + (size_t)nB * im;
    switch (f->zero_odd_even[im]) {
      case MN_ZERO: case M_ZERO:
        for (int i = 0; i < nB; i++) g[i] = (1.0 - (s->s_IP[i] * s->s_IP[i])) * Xa[im] + (s->s_IP[i] * s->s_IP[i]) * Xb[im];
        break;
      case M_ODD_FIRST:
        for (int i = 0; i < nB; i++) g[i] = s->s_IP[i] * Xb[im];
        break;
      default:
        for (int i = 0; i < nB; i++) g[i] = s->s_IP[i] * Xb[im];
        for (int k = 2; k <= f->Xmn[2 * im]; k++)
          for (int i = 0; i < nB; i++) g[i] = g[i] * s->s_IP[i];
    }
  }
}

static void apply_strong_bc_X(const gvec_base *b, const int *BC_type, const double *Xa, const double *Xb, const double *gIP,
                              double *U, int restart) {
  int nB = b->s.nBase;
  for (int im = 0; im < b->f.modes; im++) {
    int z = b->f.zero_odd_even[im];
    double BC_val[2] = {(z == MN_ZERO || z == M_ZERO) ? Xa[im] : 0.0, Xb[im]};
    if (!restart) gvec_sbase_initDOF(&b->s, gIP + (size_t)nB * im, U + (size_t)nB * im);
    gvec_sbase_applyBCtoDOF(&b->s, U + (size_t)nB * im, BC_type + 2 * im, BC_val);
  }
}

void gvec_mhd3d_init_solution(gvec_mhd3d *m, gvec_solvar *U, int which_init_in) {
  const gvec_base *B1 = &m->X1_base, *B2 = &m->X2_base, *BL = &m->LA_base;
  int nB1 = B1->s.nBase, nB2 = B2->s.nBase, nBL = BL->s.nBase;
  double *X1g = gvec_calloc((size_t)nB1 * B1->f.modes, sizeof(double));
  double *X2g = gvec_calloc((size_t)nB2 * B2->f.modes, sizeof(double));
  double *LAg = gvec_calloc((size_t)nBL * BL->f.modes, sizeof(double));
  if (which_init_in == -1) {
    for (int im = 0; im < B1->f.modes; im++) {
      m->X1_a[im] = U->X1[(size_t)nB1 * im];
      m->X1_b[im] = U->X1[(nB1 - 1) + (size_t)nB1 * im];
    }
    for (int im = 0; im < B2->f.modes; im++) {
      m->X2_a[im] = U->X2[(size_t)nB2 * im];
      m->X2_b[im] = U->X2[(nB2 - 1) + (size_t)nB2 * im];
    }
    if (m->init_average_axis) fprintf(gvec_out, "WARNING: init_average_axis ignored due to restart!\n");
  } else if (which_init_in == 0) {
    if (m->init_average_axis) init_average_axis(m);
  } else {
    GVEC_ABORT("NotImplementedError", "InitSolution: which_init=%d (VMEC) is not ported", which_init_in);
  }
  if (which_init_in != -1 && m->init_fromBConly) {
    interp_axis_edge(B1, m->X1_a, m->X1_b, X1g);
    interp_axis_edge(B2, m->X2_a, m->X2_b, X2g);
  }
  apply_strong_bc_X(B1, m->X1_BC_type, m->X1_a, m->X1_b, X1g, U->X1, which_init_in == -1);
  apply_strong_bc_X(B2, m->X2_BC_type, m->X2_a, m->X2_b, X2g, U->X2, which_init_in == -1);
  if (which_init_in != -1 && !m->init_LA) {
    if (!m->init_fromBConly) fprintf(gvec_out, "    ... lambda initialized with VMEC ...\n");
    else {
      fprintf(gvec_out, "    ... initialize lambda =0 ...\n");
      memset(LAg, 0, sizeof(double) * (size_t)nBL * BL->f.modes);
    }
  }
  for (int im = 0; im < BL->f.modes; im++) {
    double *L = U->LA + (size_t)nBL * im;
    if (BL->f.zero_odd_even[im] == MN_ZERO) {
      for (int i = 0; i < nBL; i++) L[i] = 0.0;
    } else {
      double BC_val[2] = {0.0, 0.0};
      if (which_init_in != -1) gvec_sbase_initDOF(&BL->s, LAg + (size_t)nBL * im, L);
      gvec_sbase_applyBCtoDOF(&BL->s, L, m->LA_BC_type + 2 * im, BC_val);
    }
  }
  free(X1g); free(X2g); free(LAg);
}

void gvec_mhd3d_init_LA_from_solution(gvec_mhd3d *m, gvec_solvar *U) {
  double t0 = gvec_get_time();
  fprintf(gvec_out, "    ... Initialize lambda from mapping ...\n");
  gvec_enter_subregion("reinit-lambda");
  const gvec_base *BL = &m->LA_base;
  int nB = BL->s.nBase, modes = BL->f.modes, mn_IP = m->X1_base.f.mn_IP;
  double *phiP = gvec_malloc(sizeof(double) * (size_t)nB), *chiP = gvec_malloc(sizeof(double) * (size_t)nB);
  for (int is = 0; is < nB; is++) {
    double rho = fmin(1.0 - 1.0e-12, fmax(1.0e-4, BL->s.s_IP[is]));
    phiP[is] = gvec_profile_eval_at_rho(&m->Phi_profile, rho, 1);
    chiP[is] = gvec_profile_eval_at_rho(&m->chi_profile, rho, 1);
  }
  double *LAg = gvec_calloc((size_t)nB * modes, sizeof(double)), *row = gvec_malloc(sizeof(double) * (size_t)modes);
  gvec_progress_bar(0, nB);
  double *zeta = gvec_malloc(sizeof(double) * (size_t)mn_IP);
  for (int i = 0; i < mn_IP; i++) zeta[i] = m->X1_base.f.x_IP[2 * i + 1];
  gvec_hmap_aux *xv = gvec_malloc(sizeof(gvec_hmap_aux) * (size_t)mn_IP);
  gvec_hmap_new_auxvar(&m->hmap, mn_IP, zeta, 0, xv);
  for (int is = 0; is < nB; is++) {
    double rho = fmin(1.0 - 1.0e-12, fmax(1.0e-4, BL->s.s_IP[is]));
    gvec_lambda_solve(rho, &m->hmap, xv, &m->X1_base, &m->X2_base, &BL->f, U->X1, U->X2, row, phiP[is], chiP[is]);
    for (int im = 0; im < modes; im++) LAg[is + (size_t)nB * im] = row[im];
    gvec_progress_bar(is + 1, nB);
  }
  free(xv); free(zeta);
  for (int im = 0; im < modes; im++) {
    double *L = U->LA + (size_t)nB * im;
    if (BL->f.zero_odd_even[im] == MN_ZERO) {
      for (int i = 0; i < nB; i++) L[i] = 0.0;
    } else {
      gvec_sbase_initDOF(&BL->s, LAg + (size_t)nB * im, L);
    }
    double BC_val[2] = {0.0, 0.0};
    gvec_sbase_applyBCtoDOF(&BL->s, L, m->LA_BC_type + 2 * im, BC_val);
  }
  free(LAg); free(row); free(phiP); free(chiP);
  gvec_exit_subregion("reinit-lambda");
  char b[16];
  fprintf(gvec_out, "     init lambda took [ %s sec]\n", ffmt_F(b, 9, 2, gvec_get_time() - t0));
}

/* Legacy blend = EXP(-4*((s-1)/depth)**2) over the whole array of radial points. gfortran (objdump of mhd3d.F90.o)
 * calls the libmvec SIMD exp for the array: _ZGVdN4v_exp for blocks of 4 points, _ZGVbN2v_exp for a block of 2, and
 * the scalar exp for an odd last point. The SIMD routines round differently from the scalar exp (up to a few ulp). */
#if defined(__x86_64__) && defined(GVEC_LIBMVEC)
typedef double gv4d __attribute__((vector_size(32)));
typedef double gv2d __attribute__((vector_size(16)));
extern gv4d _ZGVdN4v_exp(gv4d);
extern gv2d _ZGVbN2v_exp(gv2d);
#endif
static void blend_legacy_array(const double *s, int n, double depth, double *out) {
  int i = 0;
  for (int k = 0; k < n; k++) {
    double t = (s[k] - 1.0) / depth;
    out[k] = -4.0 * (t * t);
  }
#if defined(__x86_64__) && defined(GVEC_LIBMVEC)
  for (; i + 4 <= n; i += 4) {
    gv4d a, r;
    memcpy(&a, out + i, sizeof a);
    r = _ZGVdN4v_exp(a);
    memcpy(out + i, &r, sizeof r);
  }
  if (i + 2 <= n) {
    gv2d a, r;
    memcpy(&a, out + i, sizeof a);
    r = _ZGVbN2v_exp(a);
    memcpy(out + i, &r, sizeof r);
    i += 2;
  }
#endif
  for (; i < n; i++) out[i] = exp(out[i]);
}

static double blend(double s, double depth, int mm, int type) {
  double shift = 1.0 - depth;
  if (type == BLEND_LEGACY) {
    double v;
    blend_legacy_array(&s, 1, depth, &v);
    return v;
  } else if (s >= shift) {
    return __builtin_powi(cos(((s - shift) / (1.0 - shift) - 1.0) * PI_) / 2.0 + 0.5, mm);
  } else if (mm == 0) {
    return 1.0;
  }
  return 0.0;
}

void gvec_mhd3d_add_boundary_perturbation(gvec_mhd3d *m, gvec_solvar *U) {
  fprintf(gvec_out, "    ADD BOUNDARY PERTURBATION...\n");
  const gvec_base *bs[2] = {&m->X1_base, &m->X2_base};
  double *Xb[2] = {m->X1_b, m->X2_b}, *Xp[2] = {m->X1pert_b, m->X2pert_b}, *Uv[2] = {U->X1, U->X2};
  for (int v = 0; v < 2; v++) {
    const gvec_base *b = bs[v];
    int nB = b->s.nBase;
    double *g = gvec_malloc(sizeof(double) * (size_t)nB), *d = gvec_malloc(sizeof(double) * (size_t)nB);
    for (int im = 0; im < b->f.modes; im++) {
      Xb[v][im] = Xb[v][im] + Xp[v][im];
      if (m->boundary_perturb_type == BLEND_LEGACY) blend_legacy_array(b->s.s_IP, nB, m->boundary_perturb_depth, g);
      else
        for (int i = 0; i < nB; i++) g[i] = blend(b->s.s_IP[i], m->boundary_perturb_depth, b->f.Xmn[2 * im], m->boundary_perturb_type);
      for (int i = 0; i < nB; i++) g[i] = g[i] * Xp[v][im];
      gvec_sbase_initDOF(&b->s, g, d);
      for (int i = 0; i < nB; i++) Uv[v][i + (size_t)nB * im] = Uv[v][i + (size_t)nB * im] + d[i];
    }
    free(g); free(d);
  }
  apply_strong_bc_X(&m->X1_base, m->X1_BC_type, m->X1_a, m->X1_b, NULL, U->X1, 1);
  apply_strong_bc_X(&m->X2_base, m->X2_BC_type, m->X2_a, m->X2_b, NULL, U->X2, 1);
  fprintf(gvec_out, "    ... DONE.\n");
  gvec_print_sep();
}

void gvec_mhd3d_free(gvec_mhd3d *m) {
  gvec_mhd3d_evalfunc_free(m);
  gvec_base_free(&m->X1_base);
  gvec_base_free(&m->X2_base);
  gvec_base_free(&m->LA_base);
  gvec_sgrid_free(&m->sgrid);
  if (m->has_bff) gvec_bff_free(&m->BFF);
  gvec_hmap_free(&m->hmap);
  free(m->hmap_auxvar);
  free(m->X1_BC_type); free(m->X2_BC_type); free(m->LA_BC_type);
  free(m->X1_b); free(m->X2_b); free(m->LA_b); free(m->X1_a); free(m->X2_a); free(m->X1pert_b); free(m->X2pert_b);
  gvec_profile_free(&m->iota_profile);
  gvec_profile_free(&m->pres_profile);
  gvec_profile_free(&m->Phi_profile);
  gvec_profile_free(&m->chi_profile);
  memset(m, 0, sizeof *m);
}
