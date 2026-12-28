#include "dump.h"
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXKEYS 8192
static int initialized = 0, enabled = 0, all_iters = 0, cur_iter = 0, n_iters = 0;
static int iter_list[256];
static char dumpdir[1024];
static int nkeys = 0;
static char key_name[MAXKEYS][128];
static int key_iter[MAXKEYS], key_count[MAXKEYS];

static void dump_init(void) {
  if (initialized) return;
  initialized = 1;
  const char *d = getenv("GVEC_DUMP_DIR");
  if (!d || !*d) return;
  enabled = 1;
  snprintf(dumpdir, sizeof dumpdir, "%s", d);
  const char *it = getenv("GVEC_DUMP_ITERS");
  if (!it || !*it) it = "0,1,2,10";
  while (*it == ' ') it++;
  if (!strncmp(it, "all", 3)) {
    all_iters = 1;
  } else {
    const char *p = it;
    while (*p && n_iters < 256) {
      char *end;
      long v = strtol(p, &end, 10);
      if (end != p) iter_list[n_iters++] = (int)v;
      p = strchr(p, ',');
      if (!p) break;
      p++;
    }
  }
  printf("GVEC DUMP LAYER ENABLED, dir= %s\n", dumpdir);
  if (all_iters) printf("   iterations: all\n");
  else {
    printf("   iterations: ");
    for (int i = 0; i < n_iters; i++) printf("%d ", iter_list[i]);
    printf("\n");
  }
}

void gvec_dump_set_iter(int iter) {
  dump_init();
  cur_iter = iter;
}

int gvec_dump_on(void) {
  dump_init();
  if (!enabled) return 0;
  if (all_iters) return 1;
  for (int i = 0; i < n_iters; i++)
    if (iter_list[i] == cur_iter) return 1;
  return 0;
}

static FILE *start_file(const char *name, int ndim, const long *dims, int dtype) {
  int kk = -1;
  for (int k = 0; k < nkeys; k++)
    if (key_iter[k] == cur_iter && !strcmp(key_name[k], name)) { kk = k; break; }
  if (kk < 0 && nkeys < MAXKEYS) {
    kk = nkeys++;
    snprintf(key_name[kk], sizeof key_name[kk], "%s", name);
    key_iter[kk] = cur_iter;
    key_count[kk] = 0;
  }
  char sfx[32] = "", fname[300], path[1400];
  if (kk >= 0 && ++key_count[kk] > 1) snprintf(sfx, sizeof sfx, "_%d", key_count[kk]);
  snprintf(fname, sizeof fname, "%s%s.it%06d.bin", name, sfx, cur_iter);
  snprintf(path, sizeof path, "%s/%s", dumpdir, fname);
  FILE *f = fopen(path, "wb");
  if (!f) {
    printf("GVEC DUMP WARNING: cannot open %s\n", path);
    return NULL;
  }
  fwrite("GVECDMP1", 1, 8, f);
  int64_t nd = ndim, dt = dtype;
  fwrite(&nd, 8, 1, f);
  for (int i = 0; i < ndim; i++) { int64_t v = dims[i]; fwrite(&v, 8, 1, f); }
  fwrite(&dt, 8, 1, f);
  snprintf(path, sizeof path, "%s/index.txt", dumpdir);
  FILE *ix = fopen(path, "a");
  if (ix) { fprintf(ix, "%s C\n", fname); fclose(ix); }
  return f;
}

static void dump_r(const char *name, const double *x, int nd, const long *d) {
  if (!gvec_dump_on()) return;
  long n = 1;
  for (int i = 0; i < nd; i++) n *= d[i];
  FILE *f = start_file(name, nd, d, 1);
  if (!f) return;
  fwrite(x, 8, (size_t)n, f);
  fclose(f);
}

void gvec_dump_r0(const char *name, double x) { dump_r(name, &x, 0, NULL); }
void gvec_dump_r1(const char *name, const double *x, long n0) { long d[1] = {n0}; dump_r(name, x, 1, d); }
void gvec_dump_r2(const char *name, const double *x, long n0, long n1) { long d[2] = {n0, n1}; dump_r(name, x, 2, d); }
void gvec_dump_r3(const char *name, const double *x, long n0, long n1, long n2) {
  long d[3] = {n0, n1, n2};
  dump_r(name, x, 3, d);
}
void gvec_dump_i0(const char *name, long x) {
  if (!gvec_dump_on()) return;
  FILE *f = start_file(name, 0, NULL, 2);
  if (!f) return;
  int64_t v = x;
  fwrite(&v, 8, 1, f);
  fclose(f);
}
void gvec_dump_i1(const char *name, const int *x, long n0) {
  if (!gvec_dump_on()) return;
  long d[1] = {n0};
  FILE *f = start_file(name, 1, d, 2);
  if (!f) return;
  for (long i = 0; i < n0; i++) { int64_t v = x[i]; fwrite(&v, 8, 1, f); }
  fclose(f);
}
