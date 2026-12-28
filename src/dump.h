#ifndef GVEC_DUMP_H
#define GVEC_DUMP_H
/* C dump layer, same files as the Fortran one (tools/dbg_dump.F90, docs/dump_layer.md): GVEC_DUMP_DIR,
 * GVEC_DUMP_ITERS (default "0,1,2,10", "all"), files <name>[_k].it<iter:06d>.bin in GVECDMP1 format, index.txt.
 * The first dump call prints the same "GVEC DUMP LAYER ENABLED" lines as the Fortran layer. */

void gvec_dump_set_iter(int iter);
int gvec_dump_on(void);
void gvec_dump_r0(const char *name, double x);
void gvec_dump_r1(const char *name, const double *x, long n0);
void gvec_dump_r2(const char *name, const double *x, long n0, long n1);
void gvec_dump_r3(const char *name, const double *x, long n0, long n1, long n2);
void gvec_dump_i0(const char *name, long x);
void gvec_dump_i1(const char *name, const int *x, long n0);

#endif
