#include "ffmt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *stars(char *buf, int w) {
  memset(buf, '*', (size_t)w);
  buf[w] = 0;
  return buf;
}

static char *rjust(char *buf, int w, const char *s) {
  int n = (int)strlen(s);
  if (n > w) return stars(buf, w);
  memset(buf, ' ', (size_t)(w - n));
  memcpy(buf + (w - n), s, (size_t)n + 1);
  return buf;
}

/* gfortran writes NaN as "NaN" and infinities as "Infinity"/"+Infinity"/"-Infinity" or "Inf"/"-Inf"
 * depending on the width (libgfortran write_float.def, build_infnan_string). Positive Inf gets no sign. */
static char *infnan(char *buf, int w, double x) {
  if (isnan(x)) return w < 3 ? stars(buf, w) : rjust(buf, w, "NaN");
  if (signbit(x)) {
    if (w >= 9) return rjust(buf, w, "-Infinity");
    if (w >= 4) return rjust(buf, w, "-Inf");
    return stars(buf, w);
  }
  if (w >= 8) return rjust(buf, w, "Infinity");
  if (w >= 3) return rjust(buf, w, "Inf");
  return stars(buf, w);
}

char *ffmt_E(char *buf, int w, int d, double x) {
  if (!isfinite(x)) return infnan(buf, w, x);
  char t[64], digs[64], body[96];
  int neg = signbit(x) ? 1 : 0;
  double a = fabs(x);
  int e;
  if (d <= 0) return stars(buf, w); /* E w.0 not used by GVEC */
  /* d significant digits, correctly rounded by the C library (same as libgfortran, which uses snprintf) */
  snprintf(t, sizeof t, "%.*e", d - 1, a);
  int n = 0;
  char *p = t;
  for (; *p && *p != 'e'; p++)
    if (*p >= '0' && *p <= '9') digs[n++] = *p;
  digs[n] = 0;
  e = atoi(p + 1);
  if (a != 0.0) e += 1; /* 0.D1D2... x 10^(e+1) */
  else e = 0;
  char ex[8];
  int ae = abs(e);
  if (ae <= 99) snprintf(ex, sizeof ex, "E%c%02d", e < 0 ? '-' : '+', ae);
  else if (ae <= 999) snprintf(ex, sizeof ex, "%c%03d", e < 0 ? '-' : '+', ae);
  else return stars(buf, w);
  snprintf(body, sizeof body, "%s0.%s%s", neg ? "-" : "", digs, ex);
  int len = (int)strlen(body);
  if (len > w) {
    /* drop the optional leading zero: "-0.12E+00" -> "-.12E+00" */
    char *z = strchr(body, '0');
    memmove(z, z + 1, strlen(z));
    len--;
    if (len > w) return stars(buf, w);
  }
  return rjust(buf, w, body);
}

char *ffmt_F(char *buf, int w, int d, double x) {
  if (!isfinite(x)) return infnan(buf, w, x);
  char t[400];
  snprintf(t, sizeof t, "%.*f", d, x);
  /* gfortran prints -0.00 for negative values that round to zero; snprintf does the same */
  int len = (int)strlen(t);
  if (len > w) {
    char *z = (t[0] == '-') ? t + 1 : t;
    if (z[0] == '0' && z[1] == '.') { memmove(z, z + 1, strlen(z)); len--; }
    if (len > w) return stars(buf, w);
  }
  return rjust(buf, w, t);
}

char *ffmt_I(char *buf, int w, long v) {
  char t[32];
  snprintf(t, sizeof t, "%ld", v);
  return rjust(buf, w, t);
}

char *ffmt_Im(char *buf, int w, int m, long v) {
  char t[48];
  if (v < 0) snprintf(t, sizeof t, "-%0*ld", m, -v);
  else snprintf(t, sizeof t, "%0*ld", m, v);
  return rjust(buf, w, t);
}

char *ffmt_L(char *buf, int w, int v) {
  memset(buf, ' ', (size_t)w);
  buf[w - 1] = v ? 'T' : 'F';
  buf[w] = 0;
  return buf;
}

char *ffmt_A(char *buf, int w, const char *s) {
  int n = (int)strlen(s);
  if (n >= w) {
    memcpy(buf, s, (size_t)w);
    buf[w] = 0;
    return buf;
  }
  memset(buf, ' ', (size_t)(w - n));
  memcpy(buf + (w - n), s, (size_t)n + 1);
  return buf;
}
