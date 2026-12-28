/* Replay test for the parameter parser.
 * Reads the parameter-table lines that Fortran GVEC printed (its stdout), repeats the same GET calls in the
 * same order with the C parser on the same parameter.ini, prints the C table lines, and finally the ignored list.
 * The shell driver diffs the table/ignored lines of both outputs.
 * usage: test_readin parameter.ini fortran_stdout.txt > c_out.txt
 * Type of each GET is inferred from the printed line: "Integer array of size", "Real array of size",
 * logical (32 blanks + T/F), integer, Fortran E33.5 real, otherwise string. For DEFAULT lines the printed value
 * is passed back as the proposal (it reproduces the same printed text). */
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "gvec_util.h"
#include "readin.h"

static void trim(char *s) {
  char *b = s; while (*b == ' ') b++;
  memmove(s, b, strlen(b) + 1);
  size_t n = strlen(s); while (n && (s[n - 1] == ' ' || s[n - 1] == '\n' || s[n - 1] == '\r')) s[--n] = 0;
}
static int is_int(const char *s) { if (*s == '-' || *s == '+') s++; if (!*s) return 0; for (; *s; s++) if (!isdigit((unsigned char)*s)) return 0; return 1; }
static int is_e335(const char *s) { /* -0.12345E+01 or 0.12345+100 */
  if (*s == '-') s++;
  if (strncmp(s, "0.", 2)) return 0;
  s += 2;
  for (int i = 0; i < 5; i++) if (!isdigit((unsigned char)s[i])) return 0;
  s += 5;
  if (*s == 'E') s++;
  if (*s != '+' && *s != '-') return 0;
  s++;
  for (; *s; s++) if (!isdigit((unsigned char)*s)) return 0;
  return 1;
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: test_readin parameter.ini fortran_stdout.txt\n"); return 2; }
  FILE *f = fopen(argv[2], "r");
  if (!f) { perror(argv[2]); return 2; }
  static char line[1 << 16], next[1 << 16];
  readin_fill(argv[1]);
  int have_next = 0, ncalls = 0;
  for (;;) {
    if (have_next) { strcpy(line, next); have_next = 0; }
    else if (!fgets(line, sizeof line, f)) break;
    if (strncmp(line, " | ", 3) != 0 || strlen(line) < 3 + 30 + 3) continue;
    if (strncmp(line, " | Reading from file", 20) == 0) continue;
    /* key field: columns 3..32, separator " | " at 33..35 */
    if (strncmp(line + 33, " | ", 3) != 0) continue;
    char key[64]; memcpy(key, line + 3, 30); key[30] = 0; trim(key);
    const char *rest = line + 36;
    if (strstr(rest, "array of size (")) {
      int isreal = strstr(rest, "Real array of size (") != NULL;
      /* a28 + i4 + ") | " + a7 + " | " + values */
      char nbuf[5]; memcpy(nbuf, rest + 28, 4); nbuf[4] = 0;
      int n = atoi(nbuf);
      char dm[8]; memcpy(dm, rest + 36, 7); dm[7] = 0;
      /* collect value text including continuation lines (80 blanks + " | ") */
      static char vals[1 << 16];
      snprintf(vals, sizeof vals, "%s", rest + 46);
      for (;;) {
        if (!fgets(next, sizeof next, f)) break;
        if (strncmp(next, "                                                                                 | ", 83) == 0) {
          size_t l = strlen(vals); if (l && vals[l - 1] == '\n') vals[--l] = 0;
          strncat(vals, next + 83, sizeof vals - strlen(vals) - 1);
        } else { have_next = 1; break; }
      }
      int deflt = strncmp(dm, "DEFAULT", 7) == 0;
      int w = isreal ? 5 : 5, cnt = 0;
      size_t L = strlen(vals); if (L && vals[L - 1] == '\n') vals[--L] = 0;
      if (isreal) {
        double *p = malloc(sizeof(double) * (n > 0 ? n : 1));
        for (int i = 0; i < n && (size_t)(i * w) < L; i++) { char t[8]; memcpy(t, vals + i * w, 5); t[5] = 0; p[i] = atof(t); cnt++; }
        int nn; double *o = readin_getrealalloc(key, &nn, deflt ? p : NULL, n, 0);
        free(o); free(p);
      } else {
        int *p = malloc(sizeof(int) * (n > 0 ? n : 1));
        for (int i = 0; i < n && (size_t)(i * w) < L; i++) { char t[8]; memcpy(t, vals + i * w, 5); t[5] = 0; p[i] = atoi(t); cnt++; }
        int nn; int *o = readin_getintalloc(key, &nn, deflt ? p : NULL, n, 0);
        free(o); free(p);
      }
      ncalls++;
      continue;
    }
    char val[40]; memcpy(val, rest, 33); val[33] = 0;
    char dm[8]; memcpy(dm, rest + 36, 7); dm[7] = 0;
    int deflt = strncmp(dm, "DEFAULT", 7) == 0;
    char tv[40]; strcpy(tv, val); trim(tv);
    int logical = (strlen(val) == 33 && (val[32] == 'T' || val[32] == 'F') && strspn(val, " ") == 32);
    if (logical) { int p = val[32] == 'T'; readin_getlogical(key, deflt ? &p : NULL, 0); }
    else if (is_int(tv)) { int p = atoi(tv); readin_getint(key, deflt ? &p : NULL, 0); }
    else if (is_e335(tv)) {
      double p; char t[48]; snprintf(t, sizeof t, "%s", tv);
      char *pl = strrchr(t, '+'), *mi = strrchr(t, '-');
      char *sg = (pl && pl > t + 1) ? pl : ((mi && mi > t + 1) ? mi : NULL);
      if (sg && sg[-1] != 'E') { memmove(sg + 1, sg, strlen(sg) + 1); *sg = 'E'; }
      p = atof(t);
      readin_getreal(key, deflt ? &p : NULL, 0);
    } else { char *s = readin_getstr(key, deflt ? tv : NULL); free(s); }
    ncalls++;
  }
  fclose(f);
  readin_ignored();
  fprintf(stderr, "%d GET calls replayed\n", ncalls);
  return 0;
}
