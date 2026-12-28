/* Walk all numeric variables of a netCDF file (all groups), read each through the gvec_nc_* API by its
 * "group/name" path, print: path, Fortran-order dims, FNV-1a 64 hash of the values as doubles (or int64). */
#include <netcdf.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ncfile.h"
#include "gvec_util.h"

static uint64_t fnv(const void *p, size_t n) {
  const unsigned char *b = p;
  uint64_t h = 1469598103934665603ULL;
  for (size_t i = 0; i < n; i++) { h ^= b[i]; h *= 1099511628211ULL; }
  return h;
}

static void walk(gvec_ncfile *nc, int grp, const char *prefix) {
  int nv, ids[4096];
  nc_inq_varids(grp, &nv, ids);
  for (int i = 0; i < nv; i++) {
    char name[NC_MAX_NAME + 1], path[1024];
    nc_type t;
    nc_inq_varname(grp, ids[i], name);
    nc_inq_vartype(grp, ids[i], &t);
    snprintf(path, sizeof path, "%s%s", prefix, name);
    if (t == NC_CHAR || t == NC_STRING) continue;
    if (!gvec_nc_var_exists(nc, path)) { printf("%s NOT FOUND via API\n", path); continue; }
    long dims[16], n;
    int nd;
    printf("%s (", path);
    if (t == NC_DOUBLE || t == NC_FLOAT) {
      double *a = gvec_nc_get_double_array(nc, path, 0, &n, dims, 16, &nd);
      for (int k = 0; k < nd; k++) printf("%s%ld", k ? "," : "", dims[k]);
      printf(") f %016llx", (unsigned long long)fnv(a, sizeof(double) * (size_t)n));
      if (nd == 0) printf(" scalar=%.17g check=%.17g", a[0], gvec_nc_get_double(nc, path));
      free(a);
    } else {
      int *a = gvec_nc_get_int_array(nc, path, 0, &n, dims, 16, &nd);
      int64_t *b = malloc(sizeof(int64_t) * (size_t)(n ? n : 1));
      for (long k = 0; k < n; k++) b[k] = a[k];
      for (int k = 0; k < nd; k++) printf("%s%ld", k ? "," : "", dims[k]);
      printf(") i %016llx", (unsigned long long)fnv(b, sizeof(int64_t) * (size_t)n));
      if (nd == 0) printf(" scalar=%d check=%d", a[0], gvec_nc_get_int(nc, path));
      free(a); free(b);
    }
    printf("\n");
  }
  int ng, gids[256];
  if (nc_inq_grps(grp, &ng, gids) == NC_NOERR)
    for (int i = 0; i < ng; i++) {
      char gname[NC_MAX_NAME + 1], p2[1024];
      nc_inq_grpname(gids[i], gname);
      snprintf(p2, sizeof p2, "%s%s/", prefix, gname);
      walk(nc, gids[i], p2);
    }
}

int main(int argc, char **argv) {
  gvec_out = stderr; /* the reader's log lines must not mix with the listing on stdout */
  for (int i = 1; i < argc; i++) {
    gvec_ncfile nc;
    gvec_nc_open(&nc, argv[i]);
    walk(&nc, nc.ncid, "");
    gvec_nc_close(&nc);
  }
  return 0;
}
