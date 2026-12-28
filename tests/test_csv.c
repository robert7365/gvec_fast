/* Rewrite each reference logMinimizer CSV with the C writer (header from the column flags found in the file,
 * rows from the parsed values) and byte-compare. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "csvlog.h"

int main(int argc, char **argv) {
  int bad = 0;
  for (int a = 1; a < argc; a++) {
    FILE *f = fopen(argv[a], "r");
    if (!f) { perror(argv[a]); bad++; continue; }
    static char line[1 << 14];
    if (!fgets(line, sizeof line, f)) { fclose(f); bad++; continue; }
    gvec_csvlog L;
    const char *tmp = "/tmp/gvec_c_csv_roundtrip.csv";
    gvec_csvlog_open(&L, tmp, strstr(line, "\"tau\"") != NULL, strstr(line, "max_Dist") != NULL,
                     strstr(line, "X1_axis_0") != NULL);
    int nrow = 0;
    while (fgets(line, sizeof line, f)) {
      double v[32];
      int n = 0;
      char *p = line, *e;
      while (n < 32) {
        double x = strtod(p, &e);
        if (e == p) break;
        v[n++] = x;
        p = e;
        while (*p == ',' || *p == ' ') p++;
      }
      if (n != gvec_csvlog_ncols(&L)) printf("   row %d: %d values, header implies %d\n", nrow, n, gvec_csvlog_ncols(&L));
      gvec_csvlog_row(&L, v, n);
      nrow++;
    }
    fclose(f);
    gvec_csvlog_close(&L);
    FILE *x = fopen(argv[a], "rb"), *y = fopen(tmp, "rb");
    int ok = 1, cx, cy;
    do { cx = fgetc(x); cy = fgetc(y); if (cx != cy) { ok = 0; break; } } while (cx != EOF);
    fclose(x); fclose(y);
    printf("%s %s (%d rows)\n", ok ? "OK  " : "FAIL", argv[a], nrow);
    bad += !ok;
  }
  printf("%d files, %d failures\n", argc - 1, bad);
  return bad != 0;
}
