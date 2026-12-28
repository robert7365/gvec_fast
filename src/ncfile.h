#ifndef GVEC_NCFILE_H
#define GVEC_NCFILE_H
/* Read access to netCDF files, port of the reading part of t_ncfile (src/io_netcdf.F90, v1.5.1).
 * Variable names may contain groups ("boundary/X(::)"; GVEC's variable names include the "(:)" suffixes).
 *
 * transpose = 1 (Fortran default transpose_in=.TRUE.): dims are the netCDF/C/python shape (n0,n1,...), and the
 *   data are returned in Fortran column-major order for that shape, i.e. out[i0 + n0*(i1 + n1*i2 ...)] = var[i0][i1][i2].
 *   This is what GVEC's Fortran code sees, e.g. boundary/X(::) as X(ntheta,nzeta).
 * transpose = 0 (transpose_in=.FALSE.): dims are reversed (n_{k-1},...,n0) and the raw netCDF data are returned. */

typedef struct {
  int ncid;
  int isopen;
  char filename[256];
} gvec_ncfile;

void gvec_nc_open(gvec_ncfile *nc, const char *filename);      /* read-only; aborts on error */
void gvec_nc_close(gvec_ncfile *nc);
int gvec_nc_var_exists(gvec_ncfile *nc, const char *name);
int gvec_nc_get_ndims(gvec_ncfile *nc, const char *name);
int gvec_nc_get_dims(gvec_ncfile *nc, const char *name, long *dims, int maxdims, int transpose); /* returns ndims */
int gvec_nc_get_int(gvec_ncfile *nc, const char *name);
double gvec_nc_get_double(gvec_ncfile *nc, const char *name);
/* allocate and read the whole variable; *n = number of values; dims/ndims optional (may be NULL) */
double *gvec_nc_get_double_array(gvec_ncfile *nc, const char *name, int transpose, long *n, long *dims, int maxdims, int *ndims);
int *gvec_nc_get_int_array(gvec_ncfile *nc, const char *name, int transpose, long *n, long *dims, int maxdims, int *ndims);

#endif
