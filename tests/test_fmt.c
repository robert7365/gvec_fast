/* Compare ffmt_E / ffmt_F against gfortran output produced by fmt_golden.f90.
 * usage: test_fmt fmt_values.bin fmt_golden.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ffmt.h"

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: test_fmt values.bin golden.txt\n"); return 2; }
  FILE *fb = fopen(argv[1], "rb"), *fg = fopen(argv[2], "r");
  if (!fb || !fg) { fprintf(stderr, "cannot open inputs\n"); return 2; }
  static const struct { char t; int w, d; } spec[] = {
    {'E',23,15},{'E',21,14},{'E',22,14},{'E',11,4},{'E',12,4},{'E',15,5},{'E',33,5},{'E',8,2},{'E',8,1},
    {'F',5,2},{'F',24,19}};
  const int ns = (int)(sizeof spec / sizeof spec[0]);
  double x;
  char line[256], want[128], got[128];
  long nval = 0, nbad = 0, nlines = 0;
  while (fread(&x, sizeof x, 1, fb) == 1) {
    nval++;
    for (int k = 0; k < ns; k++) {
      if (!fgets(line, sizeof line, fg)) { fprintf(stderr, "golden file too short\n"); return 2; }
      nlines++;
      char *a = strchr(line, '['), *b = strrchr(line, ']');
      size_t n = (size_t)(b - a - 1);
      memcpy(want, a + 1, n); want[n] = 0;
      if (spec[k].t == 'E') ffmt_E(got, spec[k].w, spec[k].d, x);
      else ffmt_F(got, spec[k].w, spec[k].d, x);
      if (strcmp(got, want) != 0) {
        if (nbad < 20) printf("MISMATCH %c%d.%d x=%.17g want [%s] got [%s]\n", spec[k].t, spec[k].w, spec[k].d, x, want, got);
        nbad++;
      }
    }
  }
  printf("%ld values, %ld formatted fields, %ld mismatches\n", nval, nlines, nbad);
  return nbad ? 1 : 0;
}
