#include "ncfile.h"
#include "ffmt.h"
#include "gvec_util.h"
#include <netcdf.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void check(int err, const char *what, const char *name) {
  if (err != NC_NOERR)
    GVEC_ABORT(err == ENOENT || err == NC_ENOTNC ? "FileNotFoundError" : "netCDF_error",
               "netCDF error: '%s' when %s '%s'", nc_strerror(err), what, name);
}

void gvec_nc_open(gvec_ncfile *nc, const char *filename) {
  memset(nc, 0, sizeof *nc);
  snprintf(nc->filename, sizeof nc->filename, "%s", filename);
  int err = nc_open(filename, NC_NOWRITE, &nc->ncid);
  if (err != NC_NOERR)
    GVEC_ABORT("FileNotFoundError", "netCDF error: '%s' when opening file '%s'", nc_strerror(err), filename);
  nc->isopen = 1;
}

void gvec_nc_close(gvec_ncfile *nc) {
  if (nc->isopen) nc_close(nc->ncid);
  nc->isopen = 0;
}

/* enter the groups in "g1/g2/var"; returns 0 if a group does not exist */
static int enter_groups(gvec_ncfile *nc, const char *name, int *grpid, const char **var) {
  *grpid = nc->ncid;
  const char *p = name, *s;
  char g[256];
  while ((s = strchr(p, '/'))) {
    size_t l = (size_t)(s - p);
    if (l >= sizeof g) l = sizeof g - 1;
    memcpy(g, p, l); g[l] = 0;
    int sub;
    if (nc_inq_ncid(*grpid, g, &sub) != NC_NOERR) return 0;
    *grpid = sub;
    p = s + 1;
  }
  *var = p;
  return 1;
}

static void locate(gvec_ncfile *nc, const char *name, int *grp, int *varid) {
  const char *v;
  if (!enter_groups(nc, name, grp, &v)) GVEC_ABORT("netCDF_error", "netCDF error: group of variable '%s' not found", name);
  check(nc_inq_varid(*grp, v, varid), "finding variable", name);
}

int gvec_nc_var_exists(gvec_ncfile *nc, const char *name) {
  int grp, varid;
  const char *v;
  if (!enter_groups(nc, name, &grp, &v)) return 0;
  return nc_inq_varid(grp, v, &varid) == NC_NOERR;
}

int gvec_nc_get_ndims(gvec_ncfile *nc, const char *name) {
  int grp, varid, nd;
  locate(nc, name, &grp, &varid);
  check(nc_inq_varndims(grp, varid, &nd), "finding ndims of variable", name);
  return nd;
}

/* netCDF (C-order) shape */
static int c_shape(gvec_ncfile *nc, const char *name, long *shape) {
  int grp, varid, nd, ids[NC_MAX_VAR_DIMS];
  locate(nc, name, &grp, &varid);
  check(nc_inq_varndims(grp, varid, &nd), "finding ndims of variable", name);
  check(nc_inq_vardimid(grp, varid, ids), "finding dimensions of variable", name);
  for (int i = 0; i < nd; i++) {
    size_t len;
    check(nc_inq_dimlen(grp, ids[i], &len), "finding size of dimension of", name);
    shape[i] = (long)len;
  }
  return nd;
}

int gvec_nc_get_dims(gvec_ncfile *nc, const char *name, long *dims, int maxdims, int transpose) {
  long s[NC_MAX_VAR_DIMS];
  int nd = c_shape(nc, name, s);
  if (nd > maxdims) GVEC_ABORT("netCDF_error", "variable '%s' has %d dimensions, more than %d", name, nd, maxdims);
  for (int i = 0; i < nd; i++) dims[i] = transpose ? s[i] : s[nd - 1 - i];
  return nd;
}

/* reorder row-major data of shape s[0..nd-1] into column-major order of the same shape */
static void to_column_major(const void *in, void *out, size_t esz, const long *s, int nd) {
  long n = 1;
  for (int i = 0; i < nd; i++) n *= s[i];
  if (nd <= 1) { memcpy(out, in, esz * (size_t)n); return; }
  long idx[NC_MAX_VAR_DIMS] = {0};
  for (long k = 0; k < n; k++) { /* k runs over row-major order; idx = multi-index, last fastest */
    long o = 0;
    for (int d = nd - 1; d >= 0; d--) o = o * s[d] + idx[d];
    memcpy((char *)out + esz * (size_t)o, (const char *)in + esz * (size_t)k, esz);
    for (int d = nd - 1; d >= 0; d--) { if (++idx[d] < s[d]) break; idx[d] = 0; }
  }
}

/* '"'//TRIM(name)//'"' as A30 */
static const char *quoted30(char *buf, const char *name) {
  char q[300];
  snprintf(q, sizeof q, "\"%s\"", name);
  return ffmt_A(buf, 30, q);
}

int gvec_nc_get_int(gvec_ncfile *nc, const char *name) {
  int grp, varid, v;
  char b30[31], b8[16];
  locate(nc, name, &grp, &varid);
  check(nc_get_var_int(grp, varid, &v), "reading scalar", name);
  fprintf(gvec_out, "      read netCDF scalar %s :: %s\n", quoted30(b30, name), ffmt_I(b8, 8, v));
  return v;
}

double gvec_nc_get_double(gvec_ncfile *nc, const char *name) {
  int grp, varid;
  double v;
  char b30[31], b21[32];
  locate(nc, name, &grp, &varid);
  check(nc_get_var_double(grp, varid, &v), "reading scalar", name);
  fprintf(gvec_out, "      read netCDF scalar %s :: %s\n", quoted30(b30, name), ffmt_E(b21, 21, 11, v));
  return v;
}

/* WRITE(fmtstr,'(A,I4,A)')'(6X,A,A30,A,"["',ndims,'(I4),"]")' */
static void log_array(const char *name, int nd, const long *s, int transpose) {
  char b30[31], b4[16];
  fprintf(gvec_out, "      read netCDF array %s, shape: [", quoted30(b30, name));
  for (int i = 0; i < nd; i++) fputs(ffmt_I(b4, 4, transpose ? s[i] : s[nd - 1 - i]), gvec_out);
  fputs("]\n", gvec_out);
}

static long prepare(gvec_ncfile *nc, const char *name, int transpose, long *s, int *nd, long *dims, int maxdims,
                    int *ndims) {
  *nd = c_shape(nc, name, s);
  long n = 1;
  for (int i = 0; i < *nd; i++) n *= s[i];
  if (dims) {
    if (*nd > maxdims) GVEC_ABORT("netCDF_error", "variable '%s' has %d dimensions, more than %d", name, *nd, maxdims);
    for (int i = 0; i < *nd; i++) dims[i] = transpose ? s[i] : s[*nd - 1 - i];
  }
  if (ndims) *ndims = *nd;
  return n;
}

double *gvec_nc_get_double_array(gvec_ncfile *nc, const char *name, int transpose, long *n, long *dims, int maxdims,
                                 int *ndims) {
  long s[NC_MAX_VAR_DIMS];
  int nd, grp, varid;
  long cnt = prepare(nc, name, transpose, s, &nd, dims, maxdims, ndims);
  locate(nc, name, &grp, &varid);
  double *raw = gvec_malloc(sizeof(double) * (size_t)cnt);
  check(nc_get_var_double(grp, varid, raw), "reading array", name);
  log_array(name, nd, s, transpose);
  if (n) *n = cnt;
  if (!transpose || nd <= 1) return raw;
  double *a = gvec_malloc(sizeof(double) * (size_t)cnt);
  to_column_major(raw, a, sizeof(double), s, nd);
  free(raw);
  return a;
}

int *gvec_nc_get_int_array(gvec_ncfile *nc, const char *name, int transpose, long *n, long *dims, int maxdims,
                           int *ndims) {
  long s[NC_MAX_VAR_DIMS];
  int nd, grp, varid;
  long cnt = prepare(nc, name, transpose, s, &nd, dims, maxdims, ndims);
  locate(nc, name, &grp, &varid);
  int *raw = gvec_malloc(sizeof(int) * (size_t)cnt);
  check(nc_get_var_int(grp, varid, raw), "reading array", name);
  log_array(name, nd, s, transpose);
  if (n) *n = cnt;
  if (!transpose || nd <= 1) return raw;
  int *a = gvec_malloc(sizeof(int) * (size_t)cnt);
  to_column_major(raw, a, sizeof(int), s, nd);
  free(raw);
  return a;
}
