/* Mirror of nc_f.f90 with the C reader. usage: nc_c <file.nc> <out.bin> */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "ncfile.h"

static void wi(FILE *f, int64_t v) { fwrite(&v, 8, 1, f); }

int main(int argc, char **argv) {
  if (argc < 3) return 2;
  gvec_ncfile nc;
  gvec_nc_open(&nc, argv[1]);
  FILE *f = fopen(argv[2], "wb");
  wi(f, gvec_nc_get_int(&nc, "NFP"));
  wi(f, gvec_nc_get_int(&nc, "boundary/ntheta"));
  wi(f, gvec_nc_get_int(&nc, "boundary/nzeta"));
  wi(f, gvec_nc_var_exists(&nc, "boundary/m_max"));
  wi(f, gvec_nc_var_exists(&nc, "boundary/nonexist"));
  wi(f, gvec_nc_var_exists(&nc, "nogroup/x"));
  const char *v1[4] = {"boundary/theta(:)", "boundary/zeta(:)", "axis/zeta(:)", "axis/zeta(:)"};
  const char *v2[5] = {"boundary/X(::)", "boundary/Y(::)", "axis/xyz(::)", "axis/Nxyz(::)", "axis/Bxyz(::)"};
  long n, d[4];
  int nd;
  for (int i = 0; i < 4; i++) {
    double *a = gvec_nc_get_double_array(&nc, v1[i], 1, &n, d, 4, &nd);
    wi(f, d[0]); fwrite(a, sizeof(double), (size_t)n, f); free(a);
  }
  for (int i = 0; i < 5; i++) {
    for (int t = 1; t >= 0; t--) {
      long dd[4];
      gvec_nc_get_dims(&nc, v2[i], dd, 4, t);
      double *a = gvec_nc_get_double_array(&nc, v2[i], t, &n, d, 4, &nd);
      if (dd[0] != d[0] || dd[1] != d[1]) fprintf(stderr, "dims mismatch %s\n", v2[i]);
      wi(f, d[0]); wi(f, d[1]); fwrite(a, sizeof(double), (size_t)n, f); free(a);
    }
  }
  fclose(f);
  gvec_nc_close(&nc);
  return 0;
}
