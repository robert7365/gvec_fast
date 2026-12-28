#include "gvec_util.h"
#include "ffmt.h"
#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

FILE *gvec_out = NULL; /* set to stdout at program start (constructor below); NULL is also treated as stdout here */
__attribute__((constructor)) static void gvec_out_default(void) {
  if (!gvec_out) gvec_out = stdout;
}

static char regions[5][21];
static int iregion = 0;
static gvec_abort_handler handler = NULL;
static char last_error[GVEC_MAXLEN];

static FILE *out(void) { return gvec_out ? gvec_out : stdout; }

void gvec_reset_subregion(void) {
  iregion = 0;
  memset(regions, 0, sizeof regions);
}

void gvec_enter_subregion(const char *name) {
  if (iregion >= 5) GVEC_ABORT(NULL, "active subregion reached maximum depth of 5");
  iregion++;
  snprintf(regions[iregion - 1], sizeof regions[0], "%s", name); /* CHARACTER(LEN=20): truncated */
}

void gvec_exit_subregion(const char *name) {
  char n[21];
  snprintf(n, sizeof n, "%s", name);
  if (iregion == 0 || strcmp(n, regions[iregion - 1]) != 0)
    GVEC_ABORT(NULL, "trying to exit subregion '%s', but currently active subregion is '%s'", n,
               iregion ? regions[iregion - 1] : "");
  regions[iregion - 1][0] = 0;
  iregion--;
}

void gvec_set_abort_handler(gvec_abort_handler h) { handler = h; }
const char *gvec_last_error(void) { return last_error; }

void gvec_abort_at(const char *file, int line, const char *typeinfo, const long *intinfo, const double *realinfo,
                   const char *fmt, ...) {
  char msg[GVEC_MAXLEN / 2], extra[96] = "", buf[64];
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg, sizeof msg, fmt, ap);
  va_end(ap);
  /* regions joined by "." */
  char reg[128] = "";
  for (int i = 0; i < iregion; i++) {
    if (i) strncat(reg, ".", sizeof reg - strlen(reg) - 1);
    strncat(reg, regions[i], sizeof reg - strlen(reg) - 1);
  }
  gvec_reset_subregion();
  /* globals.F90 Abort: IntString = ",IntInfo="//TRIM(I8 text), RealString = ",RealInfo="//TRIM(F24.19 text); TRIM removes
   * trailing blanks only, so the blank padding of the number formats stays in the message */
  if (intinfo) {
    ffmt_I(buf, 8, *intinfo);
    snprintf(extra, sizeof extra, ",IntInfo=%s", buf);
  }
  if (realinfo) {
    ffmt_F(buf, 24, 19, *realinfo);
    size_t l = strlen(extra);
    snprintf(extra + l, sizeof extra - l, ",RealInfo=%s", buf);
  }
  snprintf(last_error, sizeof last_error, "%s | %s | %s%s", reg, typeinfo ? typeinfo : "RuntimeError", msg, extra);
  /* banner (Fortran writes literal "\n" sequences because of -fbackslash they become newlines) */
  fprintf(out(), " _____________________________________________________________________________\n"
                 "Program abort caused on Proc            0\n"
                 "  in File : %s Line %11d\n"
                 "Message: %s\n", file, line, last_error);
  fflush(out());
  if (handler) handler(last_error);
  exit(2);
}

double gvec_get_time(void) { return (double)clock() / (double)CLOCKS_PER_SEC; }

static int pb_oldpercent = 0;
static double pb_start = 0.0;
void gvec_progress_bar(int iter, int n_iter) {
  FILE *o = out();
  char b[16];
  if (iter <= 0) {
    pb_oldpercent = 0;
    pb_start = gvec_get_time();
    fprintf(o, "    |       10%%       20%%       30%%       40%%       50%%       60%%       70%%       80%%       90%%      100%%| ... of %s\n",
            ffmt_I(b, 8, n_iter));
    fputs("    |", o);
    fflush(o);
  } else {
    int newpercent = (int)floor((double)iter / (double)n_iter * (100.0 + 1.0e-12));
    for (int k = 0; k < newpercent - pb_oldpercent; k++) fputc('.', o);
    if (newpercent - pb_oldpercent > 0) fflush(o);
    pb_oldpercent = newpercent;
    if (newpercent == 100) fprintf(o, "| [%s sec ]\n", ffmt_F(b, 8, 2, gvec_get_time() - pb_start));
  }
}

void gvec_print_sep(void) {
  char s[134];
  memset(s, '=', 132);
  s[132] = '\n';
  s[133] = '\0';
  fputs(s, out());
}

/* gfortran list-directed REAL(8): 0.1 <= |x| < 1e16 as F with 17 significant digits, otherwise E with 3-digit
 * exponent field; leading blanks to width 25 (approximation) */
const char *gvec_fmt_list_real(double x) {
  static char b[64];
  double a = fabs(x);
  if (x == 0.0) snprintf(b, sizeof b, "   0.0000000000000000     ");
  else if (a >= 0.1 && a < 1e16) {
    int e = (int)floor(log10(a)) + 1;
    snprintf(b, sizeof b, "%*.*f     ", 20, 17 - e > 0 ? 17 - e : 0, x);
  } else {
    char t[40];
    snprintf(t, sizeof t, "%.16E", x);
    char *p = strchr(t, 'E');
    int ex = atoi(p + 1);
    *p = '\0';
    snprintf(b, sizeof b, "%22sE%c%03d", t, ex < 0 ? '-' : '+', ex < 0 ? -ex : ex);
  }
  return b;
}

const char *gvec_fmt_list_iir(int a, int bb, double x) {
  static char b[128];
  snprintf(b, sizeof b, "%12d%12d%s", a, bb, gvec_fmt_list_real(x));
  return b;
}

void *gvec_malloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) GVEC_ABORT(NULL, "out of memory (%zu bytes)", n);
  return p;
}
void *gvec_calloc(size_t n, size_t size) {
  void *p = calloc(n ? n : 1, size ? size : 1);
  if (!p) GVEC_ABORT(NULL, "out of memory (%zu x %zu bytes)", n, size);
  return p;
}
void *gvec_realloc(void *q, size_t n) {
  void *p = realloc(q, n ? n : 1);
  if (!p) GVEC_ABORT(NULL, "out of memory (%zu bytes)", n);
  return p;
}
char *gvec_strdup(const char *s) {
  size_t n = strlen(s);
  char *p = gvec_malloc(n + 1);
  memcpy(p, s, n + 1);
  return p;
}
