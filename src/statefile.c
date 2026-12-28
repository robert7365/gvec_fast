#define _POSIX_C_SOURCE 200809L
#include "statefile.h"
#include "ffmt.h"
#include "gvec_util.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* header lines, verbatim from restart.F90 WriteState (v1.5.1) */
static const char *H_LEVEL = "## MHD3D Solution... outputLevel and fileID:";
static const char *H_GRID  = "## grid: nElems, gridType #################################################################################";
static const char *H_SP    = "## grid: sp(0:nElems)";
static const char *H_GLOB  = "## global: nfp,degGP,mn_nyq(2),hmap #######################################################################";
static const char *H_BASE[3] = {
  "## X1_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ###################################",
  "## X2_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ###################################",
  "## LA_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ###################################"};
static const char *H_DOFS[3] = {
  "## X1: m,n,X1(1:nbase,iMode) ##############################################################################",
  "## X2: m,n,X2(1:nbase,iMode) ##############################################################################",
  "## LA: m,n,LA(1:nbase,iMode) ##############################################################################"};
static const char *H_PROF  = "## at X1_base IP point positions (size nBase): spos,phi,chi,iota,pressure  ################################";
static const char *H_TOT   = "## a_minor,r_major,volume  ################################################################################";

void gvec_statefile_name(char *buf, size_t n, const char *project, int outputLevel, int fileID) {
  char a[8], b[12];
  ffmt_Im(a, 4, 4, outputLevel);
  ffmt_Im(b, 8, 8, fileID);
  snprintf(buf, n, "%s_State_%s_%s.dat", project, a, b);
}

/* ------------------------------------------------------------------ writer */
static void w_ints(FILE *f, const int *v, int n) { /* (*(I8,:,",")) */
  char b[16];
  for (int i = 0; i < n; i++) { fputs(ffmt_I(b, 8, v[i]), f); if (i + 1 < n) fputc(',', f); }
  fputc('\n', f);
}
static void w_reals(FILE *f, const double *v, int n) { /* (*(E23.15,:,",")) */
  char b[32];
  for (int i = 0; i < n; i++) { fputs(ffmt_E(b, 23, 15, v[i]), f); if (i + 1 < n) fputc(',', f); }
  fputc('\n', f);
}

int gvec_statefile_write(const char *filename, const gvec_state_file *st) {
  FILE *f = fopen(filename, "w");
  if (!f) GVEC_ABORT("FileNotFoundError", "cannot open state file '%s' for writing", filename);
  char a[8], b[12];
  fprintf(f, "%s\n%s,%s\n", H_LEVEL, ffmt_Im(a, 4, 4, st->outputLevel), ffmt_Im(b, 8, 8, st->fileID));
  fprintf(f, "%s\n", H_GRID);
  int g[2] = {st->nElems, st->grid_type};
  w_ints(f, g, 2);
  fprintf(f, "%s\n", H_SP);
  w_reals(f, st->sp, st->nElems + 1);
  fprintf(f, "%s\n", H_GLOB);
  int gl[5] = {st->nfp, st->degGP, st->mn_nyq[0], st->mn_nyq[1], st->which_hmap};
  w_ints(f, gl, 5);
  for (int v = 0; v < 3; v++) {
    fprintf(f, "%s\n", H_BASE[v]);
    const gvec_state_base *B = &st->base[v];
    int bi[6] = {B->nbase, B->deg, B->continuity, B->modes, B->sin_cos, B->excl_mn_zero};
    w_ints(f, bi, 6);
  }
  for (int v = 0; v < 3; v++) {
    fprintf(f, "%s\n", H_DOFS[v]);
    const gvec_state_base *B = &st->base[v];
    char ib[16];
    for (int im = 0; im < B->modes; im++) {  /* (2(I8,","),*(E23.15,:,",")) */
      fputs(ffmt_I(ib, 8, st->mn[v][2 * im]), f); fputc(',', f);
      fputs(ffmt_I(ib, 8, st->mn[v][2 * im + 1]), f); fputc(',', f);
      w_reals(f, st->dofs[v] + (size_t)im * B->nbase, B->nbase);
    }
  }
  fprintf(f, "%s\n", H_PROF);
  for (int is = 0; is < st->base[GVEC_X1].nbase; is++) w_reals(f, st->profiles + 5 * is, 5);
  fprintf(f, "%s\n", H_TOT);
  double t[3] = {st->a_minor, st->r_major, st->volume};
  w_reals(f, t, 3);
  if (fclose(f)) GVEC_ABORT(NULL, "error writing state file '%s'", filename);
  return 0;
}

/* ------------------------------------------------------------------ reader (list-directed, like READ(u,*)) */
typedef struct { FILE *f; char *line; size_t cap; char *p; const char *fn; } rd;

static int rd_line(rd *r) {
  ssize_t n = getline(&r->line, &r->cap, r->f);
  if (n < 0) return 0;
  r->p = r->line;
  return 1;
}
/* READ(u,*) with an empty list: skip one record */
static void rd_skip(rd *r) { if (!rd_line(r)) GVEC_ABORT(NULL, "state file '%s': unexpected end of file", r->fn); r->p = NULL; }
/* next value token; a READ statement starts at a new record, values may continue over further records */
static char *rd_tok(rd *r) {
  for (;;) {
    if (r->p) {
      while (*r->p == ' ' || *r->p == ',' || *r->p == '\t' || *r->p == '\r' || *r->p == '\n') r->p++;
      if (*r->p) {
        char *s = r->p;
        while (*r->p && *r->p != ' ' && *r->p != ',' && *r->p != '\t' && *r->p != '\r' && *r->p != '\n') r->p++;
        if (*r->p) *r->p++ = 0;
        return s;
      }
    }
    if (!rd_line(r)) GVEC_ABORT(NULL, "state file '%s': unexpected end of file", r->fn);
  }
}
static void rd_begin(rd *r) { r->p = NULL; } /* each Fortran READ starts with a new record */
static int rd_int(rd *r) {
  char *t = rd_tok(r), *e;
  long v = strtol(t, &e, 10);
  if (*e) GVEC_ABORT(NULL, "state file '%s': expected integer, got '%s'", r->fn, t);
  return (int)v;
}
static double rd_real(rd *r) {
  char *t = rd_tok(r), *e;
  for (char *c = t; *c; c++) if (*c == 'D' || *c == 'd') *c = 'E';
  double v = strtod(t, &e);
  if (*e) GVEC_ABORT(NULL, "state file '%s': expected real, got '%s'", r->fn, t);
  return v;
}

int gvec_statefile_read(const char *filename, gvec_state_file *st) {
  memset(st, 0, sizeof *st);
  rd r = {0};
  r.fn = filename;
  r.f = fopen(filename, "r");
  if (!r.f) GVEC_ABORT("FileNotFoundError", "STATEFILE: %s DOES NOT EXIST!!", filename);
  rd_skip(&r);
  rd_begin(&r); st->outputLevel = rd_int(&r); st->fileID = rd_int(&r);
  rd_skip(&r);
  rd_begin(&r); st->nElems = rd_int(&r); st->grid_type = rd_int(&r);
  rd_skip(&r);
  st->sp = gvec_malloc(sizeof(double) * (size_t)(st->nElems + 1));
  rd_begin(&r); for (int i = 0; i <= st->nElems; i++) st->sp[i] = rd_real(&r);
  rd_skip(&r);
  rd_begin(&r);
  st->nfp = rd_int(&r); st->degGP = rd_int(&r); st->mn_nyq[0] = rd_int(&r); st->mn_nyq[1] = rd_int(&r);
  st->which_hmap = rd_int(&r);
  for (int v = 0; v < 3; v++) {
    rd_skip(&r);
    rd_begin(&r);
    gvec_state_base *B = &st->base[v];
    B->nbase = rd_int(&r); B->deg = rd_int(&r); B->continuity = rd_int(&r);
    B->modes = rd_int(&r); B->sin_cos = rd_int(&r); B->excl_mn_zero = rd_int(&r);
  }
  for (int v = 0; v < 3; v++) {
    gvec_state_base *B = &st->base[v];
    st->mn[v] = gvec_malloc(sizeof(int) * 2 * (size_t)B->modes);
    st->dofs[v] = gvec_malloc(sizeof(double) * (size_t)B->modes * (size_t)B->nbase);
    rd_skip(&r);
    for (int im = 0; im < B->modes; im++) {
      rd_begin(&r);
      st->mn[v][2 * im] = rd_int(&r);
      st->mn[v][2 * im + 1] = rd_int(&r);
      for (int ib = 0; ib < B->nbase; ib++) st->dofs[v][(size_t)im * B->nbase + ib] = rd_real(&r);
    }
  }
  rd_skip(&r);
  int nb = st->base[GVEC_X1].nbase;
  st->profiles = gvec_malloc(sizeof(double) * 5 * (size_t)nb);
  for (int is = 0; is < nb; is++) { rd_begin(&r); for (int k = 0; k < 5; k++) st->profiles[5 * is + k] = rd_real(&r); }
  rd_skip(&r);
  rd_begin(&r);
  st->a_minor = rd_real(&r); st->r_major = rd_real(&r); st->volume = rd_real(&r);
  free(r.line);
  fclose(r.f);
  return 0;
}

void gvec_statefile_free(gvec_state_file *st) {
  free(st->sp); free(st->profiles);
  for (int v = 0; v < 3; v++) { free(st->mn[v]); free(st->dofs[v]); }
  memset(st, 0, sizeof *st);
}
