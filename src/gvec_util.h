#ifndef GVEC_UTIL_H
#define GVEC_UTIL_H
/* Global output stream, subregion stack and abort handling (port of parts of MODgvec_Globals). */
#include <stdio.h>

#define GVEC_MAXLEN 16384 /* MODgvec_Globals: MAXLEN */

/* All GVEC text output goes here (Fortran UNIT_stdOut). Default: stdout. */
extern FILE *gvec_out;

/* subregions for error messages (max depth 5, names up to 20 characters as in Fortran) */
void gvec_reset_subregion(void);
void gvec_enter_subregion(const char *name);
void gvec_exit_subregion(const char *name);

/* Abort with the Fortran message layout "<regions> | <TypeInfo> | <message>[,IntInfo=..][,RealInfo=..]".
 * typeinfo NULL means "RuntimeError". intinfo/realinfo may be NULL.
 * If a handler is set (gvec_set_abort_handler), it is called with the message and must not return
 * (e.g. longjmp); otherwise the process exits with status 2 (Fortran ERROR STOP 2). */
void gvec_abort_at(const char *file, int line, const char *typeinfo, const long *intinfo, const double *realinfo,
                   const char *fmt, ...) __attribute__((format(printf, 6, 7), noreturn));
#define GVEC_ABORT(type, ...) gvec_abort_at(__FILE__, __LINE__, (type), NULL, NULL, __VA_ARGS__)

typedef void (*gvec_abort_handler)(const char *errmsg);
void gvec_set_abort_handler(gvec_abort_handler h);
const char *gvec_last_error(void);

/* Optimisation barrier on a double held in an SSE/AVX register: the value is materialised as rounded, so the compiler
 * cannot contract the multiplication that produced it into a later FMA. Used where gfortran's contraction choice
 * has to be reproduced exactly (with explicit fma() for the fused operations). */
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#define GVEC_NOFUSE(x) __asm__("" : "+x"(x))
#else
#define GVEC_NOFUSE(x) __asm__("" : "+r"(x))
#endif

/* GetTime: CPU_TIME in the serial build (process CPU seconds) */
double gvec_get_time(void);
/* ProgressBar(iter, n_iter): iter <= 0 initialises */
void gvec_progress_bar(int iter, int n_iter);

/* WRITE(UNIT_stdOut,fmt_sep): 132 '=' */
void gvec_print_sep(void);
/* list-directed output (WRITE(*,*)) of a REAL(8) and of (int, int, real), approximation of the gfortran layout,
 * only used in rare warning lines; returns a static buffer */
const char *gvec_fmt_list_real(double x);
const char *gvec_fmt_list_iir(int a, int b, double x);

void *gvec_malloc(size_t n);
void *gvec_calloc(size_t n, size_t size);
void *gvec_realloc(void *p, size_t n);
char *gvec_strdup(const char *s);

#endif
