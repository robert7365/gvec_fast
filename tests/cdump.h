/* C reader/writer for the GVECDMP1 dump format (see tools/gvecdump.py). Header-only, for test drivers. */
#ifndef CDUMP_H
#define CDUMP_H
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void cdump_write(const char *dir, const char *name, int ndim, const long *dims, int isint, const void *data) {
  char fn[1024];
  snprintf(fn, sizeof fn, "%s/%s.it000000.bin", dir, name);
  FILE *f = fopen(fn, "wb");
  if (!f) { perror(fn); exit(3); }
  fwrite("GVECDMP1", 1, 8, f);
  int64_t nd = ndim, n = 1, dt = isint ? 2 : 1;
  fwrite(&nd, 8, 1, f);
  for (int i = 0; i < ndim; i++) { int64_t d = dims[i]; fwrite(&d, 8, 1, f); n *= d; }
  fwrite(&dt, 8, 1, f);
  if (isint) { const int *a = data; for (int64_t i = 0; i < n; i++) { int64_t v = a[i]; fwrite(&v, 8, 1, f); } }
  else fwrite(data, 8, (size_t)n, f);
  fclose(f);
}
static void cdump_r(const char *dir, const char *name, const double *a, int ndim, long d0, long d1, long d2, long d3) {
  long d[4] = {d0, d1, d2, d3};
  cdump_write(dir, name, ndim, d, 0, a);
}
__attribute__((unused)) static void cdump_i(const char *dir, const char *name, const int *a, int ndim, long d0, long d1, long d2) {
  long d[3] = {d0, d1, d2};
  cdump_write(dir, name, ndim, d, 1, a);
}
/* read a float64 dump; returns malloc'd data, n = number of values */
static double *cdump_read(const char *dir, const char *name, long *n) {
  char fn[1024];
  snprintf(fn, sizeof fn, "%s/%s.it000000.bin", dir, name);
  FILE *f = fopen(fn, "rb");
  if (!f) { perror(fn); exit(3); }
  char m[8];
  int64_t nd, d, dt, cnt = 1;
  if (fread(m, 1, 8, f) != 8 || memcmp(m, "GVECDMP1", 8)) { fprintf(stderr, "bad dump %s\n", fn); exit(3); }
  if (fread(&nd, 8, 1, f) != 1) exit(3);
  for (int64_t i = 0; i < nd; i++) { if (fread(&d, 8, 1, f) != 1) exit(3); cnt *= d; }
  if (fread(&dt, 8, 1, f) != 1 || dt != 1) { fprintf(stderr, "%s is not float64\n", fn); exit(3); }
  double *a = malloc(sizeof(double) * (size_t)(cnt ? cnt : 1));
  if (fread(a, 8, (size_t)cnt, f) != (size_t)cnt) exit(3);
  fclose(f);
  *n = (long)cnt;
  return a;
}
#endif
