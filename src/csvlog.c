#include "csvlog.h"
#include "ffmt.h"
#include "gvec_util.h"

void gvec_csvlog_name(char *buf, size_t n, const char *project, int outputLevel) {
  char a[8];
  snprintf(buf, n, "logMinimizer_%s_%s.csv", project, ffmt_Im(a, 4, 4, outputLevel));
}

void gvec_csvlog_open(gvec_csvlog *L, const char *filename, int accel, int dist, int axis) {
  L->f = fopen(filename, "w");
  if (!L->f) GVEC_ABORT("FileNotFoundError", "cannot open log file '%s'", filename);
  L->accel = accel; L->dist = dist; L->axis = axis;
  fputs("\"#iterations\",\"runtime(s)\",\"min_dt\",\"max_dt\"", L->f);
  fputs(",\"W_MHD3D\",\"min_dW\",\"max_dW\",\"sum_dW\"", L->f);
  fputs(",\"normF_X1\",\"normF_X2\",\"normF_LA\"", L->f);
  if (accel) fputs(",\"tau\",\"normV_X1\",\"normV_X2\",\"normV_LA\"", L->f);
  if (dist) fputs(",\"max_Dist\",\"avg_Dist\"", L->f);
  if (axis) fputs(",\"X1_axis_0\",\"X2_axis_0\",\"X1_axis_1\",\"X2_axis_1\"", L->f);
  fputs(" \n", L->f); /* WRITE(u,'(A)') ' ' ends the non-advancing header record */
}

int gvec_csvlog_ncols(const gvec_csvlog *L) { return 11 + 4 * L->accel + 2 * L->dist + 4 * L->axis; }

void gvec_csvlog_row(gvec_csvlog *L, const double *v, int n) {
  char b[32];
  for (int i = 0; i < n; i++) { fputs(ffmt_E(b, 23, 15, v[i]), L->f); if (i + 1 < n) fputc(',', L->f); }
  fputc('\n', L->f);
}

void gvec_csvlog_close(gvec_csvlog *L) {
  if (L->f) fclose(L->f);
  L->f = NULL;
}
