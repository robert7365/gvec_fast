/* Edge-case driver for the C parser. Mirror of edge_f.f90 (same calls, same order). */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "readin.h"

static void pr(double x) { uint64_t b; memcpy(&b, &x, 8); printf("VAL real %016llX\n", (unsigned long long)b); }
static void pi(int k) { printf("VAL int %d\n", k); }
static void pl(int b) { printf("VAL log %c\n", b ? 'T' : 'F'); }
static void ps(char *s) { printf("VAL str [%s]\n", s); free(s); }

int main(void) {
  int i, ia[3], n, ia2[2];
  double ra[3], ra2[2];
  readin_fill("edge.ini");
  ps(readin_getstr("ProjectName", NULL));
  pi(readin_getint("nfp", NULL, 0));
  ps(readin_getstr("mixed_case_key", NULL));
  pr(readin_getreal("real1", NULL, 0));
  pr(readin_getreal("real2", NULL, 0));
  pr(readin_getreal("real3", NULL, 0));
  pr(readin_getreal("real4", NULL, 0));
  pr(readin_getreal("real5", NULL, 0));
  pl(readin_getlogical("logi1", NULL, 0));
  pl(readin_getlogical("logi2", NULL, 0));
  pl(readin_getlogical("logi3", NULL, 0));
  readin_getintarray("intarr", 3, NULL, 0, 0, ia); for (i = 0; i < 3; i++) pi(ia[i]);
  readin_getrealarray("realarr", 3, NULL, 0, 0, ra); for (i = 0; i < 3; i++) pr(ra[i]);
  int *ial = readin_getintalloc("longarr", &n, NULL, 0, 0); for (i = 0; i < n; i++) pi(ial[i]); free(ial);
  double *ral = readin_getrealalloc("longreal", &n, NULL, 0, 0); for (i = 0; i < n; i++) pr(ral[i]); free(ral);
  pr(readin_getreal("X1_b_cos(1;-15)", NULL, 0));
  pr(readin_getreal("X1_b_cos( 2;3)", NULL, 0));
  pi(readin_getint("dup", NULL, 0));
  pi(readin_getint("dup", NULL, 0));
  ps(readin_getstr("str_hash", NULL));
  { int p = 7; pi(readin_getint("missing_int", &p, 0)); }
  { double p = 0.1; pr(readin_getreal("missing_real", &p, 0)); }
  { double p = 1.0 / 3.0; pr(readin_getreal("missing_third", &p, 0)); }
  { double p = 2.0e-7; pr(readin_getreal("missing_quiet", &p, 1)); }
  { int p = 0; pl(readin_getlogical("missing_log", &p, 0)); }
  { int p[2] = {5, -6}; readin_getintarray("missing_ia", 2, p, 2, 0, ia2); for (i = 0; i < 2; i++) pi(ia2[i]); }
  { double p[2] = {0.1, 1.0 / 3.0}; readin_getrealarray("missing_ra", 2, p, 2, 0, ra2); for (i = 0; i < 2; i++) pr(ra2[i]); }
  ps(readin_getstr("missing_str", "_sincos_"));
  pi(readin_getint("ab", NULL, 0));
  readin_getrealarray("rep", 2, NULL, 0, 0, ra2); for (i = 0; i < 2; i++) pr(ra2[i]);
  readin_getintarray("cont", 3, NULL, 0, 0, ia); for (i = 0; i < 3; i++) pi(ia[i]);
  ps(readin_getstr("upperval", NULL));
  { int p = 0; pi(readin_cntstr("unused_key", &p)); }
  { int p = -1; pi(readin_cntstr("not_there", &p)); }
  readin_ignored();
  return 0;
}
