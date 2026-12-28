#ifndef GVEC_CSVLOG_H
#define GVEC_CSVLOG_H
/* Minimizer log logMinimizer_<Project>_<outputLevel:I4.4>.csv (StartLogging_MHD3D / Logging_MHD3D, v1.5.1). */
#include <stdio.h>
#include <stddef.h>

typedef struct {
  FILE *f;
  int accel, dist, axis; /* optional column groups: tau+normV (3), max/avg distance, axis positions (4) */
} gvec_csvlog;

void gvec_csvlog_name(char *buf, size_t n, const char *project, int outputLevel);
/* create (STATUS='REPLACE') and write the header line */
void gvec_csvlog_open(gvec_csvlog *L, const char *filename, int accel, int dist, int axis);
/* one data line: n values, Fortran (*(e23.15,:,",")) */
void gvec_csvlog_row(gvec_csvlog *L, const double *v, int n);
void gvec_csvlog_close(gvec_csvlog *L);
/* number of columns implied by the flags */
int gvec_csvlog_ncols(const gvec_csvlog *L);

#endif
