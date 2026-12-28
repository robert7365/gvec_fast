/* Port of MODgvec_ReadInTools (GVEC v1.5.1 src/globals/readintools.F90). */
#define _POSIX_C_SOURCE 200809L
#include "readin.h"
#include "ffmt.h"
#include "gvec_util.h"
#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

typedef struct node { char *s; struct node *prev, *next; } node;
static node *first = NULL;
static int done = 0;

#define OUT (gvec_out ? gvec_out : stdout)

int readin_done(void) { return done; }

/* ---------------------------------------------------------------- string helpers (Fortran semantics) */
static void remove_blanks(char *s) { /* removes ' ' only (not tabs) */
  char *w = s;
  for (char *r = s; *r; r++)
    if (*r != ' ') *w++ = *r;
  *w = 0;
}
static void rtrim(char *s) { size_t n = strlen(s); while (n && s[n - 1] == ' ') s[--n] = 0; }

/* replace every occurrence of find by rep (rep may be "") -- Fortran replace() */
static char *replace_all(const char *s, const char *find, const char *rep) {
  size_t lf = strlen(find), lr = strlen(rep), cap = strlen(s) + 1;
  const char *p;
  size_t cnt = 0;
  for (p = s; (p = strstr(p, find)); p += lf) cnt++;
  cap += cnt * (lr > lf ? lr - lf : 0);
  char *o = gvec_malloc(cap), *w = o;
  for (p = s;;) {
    const char *q = strstr(p, find);
    if (!q) { strcpy(w, p); break; }
    memcpy(w, p, (size_t)(q - p)); w += q - p;
    memcpy(w, rep, lr); w += lr;
    p = q + lf;
  }
  return o;
}
static void lowcase_to_eq(char *s) { /* LowCase: only up to the first '=' */
  for (; *s && *s != '='; s++)
    if (*s >= 'A' && *s <= 'Z') *s = (char)(*s - 'A' + 'a');
}

static node *new_node(const char *s, node *after) {
  node *n = gvec_calloc(1, sizeof *n);
  n->s = gvec_strdup(s);
  if (after) { n->prev = after; after->next = n; } else first = n;
  return n;
}
static void delete_node(node *n) {
  if (n->next) n->next->prev = n->prev;
  if (n == first) first = n->next; else n->prev->next = n->next;
  free(n->s);
  free(n);
}

/* ---------------------------------------------------------------- FillStrings */
void readin_fill(const char *inifile) {
  if (done) return;
  gvec_enter_subregion("read-parameterfile");
  char fname[301];
  snprintf(fname, sizeof fname, "%s", inifile); /* CHARACTER(LEN=300) */
  rtrim(fname);
  fprintf(OUT, " | Reading from file \"%s\":\n", fname);
  FILE *f = fopen(fname, "rb");
  if (!f) GVEC_ABORT("FileNotFoundError", "parameter file '%s' file does not exist.", fname);
  char *line = gvec_malloc(GVEC_MAXLEN + 2);
  node *last = NULL;
  for (;;) {
    /* READ(u,'(A)'): one record, truncated to MAXLEN characters */
    int c, n = 0, any = 0;
    while ((c = fgetc(f)) != EOF && c != '\n') {
      any = 1;
      if (n < GVEC_MAXLEN) line[n++] = (char)c;
    }
    if (c == EOF && !any) break;
    line[n] = 0;
    char *s = strchr(line, '!'); if (s) *s = 0;   /* Split at "!" */
    s = strchr(line, '#'); if (s) *s = 0;         /* Split at "#" */
    rtrim(line);
    remove_blanks(line);
    char *t1 = replace_all(line, "(/", "");
    char *t2 = replace_all(t1, "/)", "");
    free(t1);
    lowcase_to_eq(t2);
    rtrim(t2);
    if (strlen(t2) > 2) last = new_node(t2, last);
    free(t2);
    if (c == EOF) break;
  }
  fclose(f);
  free(line);
  /* line continuation "&" */
  node *n = first;
  while (n) {
    char *amp = strchr(n->s, '&');
    if (amp) {
      *amp = 0;
      node *nx = n->next;
      if (!nx) GVEC_ABORT("InvalidParameterError", "parameter file readin: line continuation '&' in the last line");
      size_t l1 = strlen(n->s), l2 = strlen(nx->s);
      char *m = gvec_malloc(l1 + l2 + 1);
      memcpy(m, n->s, l1); memcpy(m + l1, nx->s, l2 + 1);
      free(n->s); n->s = m;
      delete_node(nx);
    } else n = n->next;
  }
  for (n = first; n; n = n->next) {
    if (strlen(n->s) >= GVEC_MAXLEN) {
      long ii = GVEC_MAXLEN;
      gvec_abort_at(__FILE__, __LINE__, NULL, &ii, NULL, "parameter file readin: Line of input file might be longer than MAXLEN.");
    }
  }
  done = 1;
  gvec_exit_subregion("read-parameterfile");
}

void readin_ignored(void) {
  if (!first) return;
  for (int i = 0; i < 132; i++) fputc('-', OUT);
  fputc('\n', OUT);
  fprintf(OUT, " THE FOLLOWING INI-FILE PARAMETERS WERE IGNORED:\n");
  while (first) {
    fprintf(OUT, " |- %s\n", first->s);
    delete_node(first);
  }
  for (int i = 0; i < 132; i++) fputc('-', OUT);
  fputc('\n', OUT);
}

void readin_finalize(void) {
  if (first) readin_ignored();
  done = 0;
}

/* ---------------------------------------------------------------- FindStr */
/* returns malloc'd value string; *defmsg = "*CUSTOM" or "DEFAULT" */
static char *find_str(const char *key, const char **defmsg, const char *prop) {
  *defmsg = "*CUSTOM";
  char *k = gvec_strdup(key);
  lowcase_to_eq(k);
  remove_blanks(k);
  size_t lk = strlen(k);
  char *keq = gvec_malloc(lk + 2);
  memcpy(keq, k, lk); keq[lk] = '='; keq[lk + 1] = 0;
  for (node *n = first; n; n = n->next) {
    if (strncmp(n->s, keq, lk + 1) == 0) {
      char *v = replace_all(n->s, keq, "");
      delete_node(n);
      free(k); free(keq);
      return v;
    }
  }
  if (!prop) {
    char msg[600];
    snprintf(msg, sizeof msg, "missing necessary parameter '%s'", k);
    free(k); free(keq);
    GVEC_ABORT("MissingParameterError", "%s", msg);
  }
  free(k); free(keq);
  char *v = gvec_strdup(prop);
  rtrim(v);
  if (v[0] != '@') *defmsg = "DEFAULT";
  return v;
}

/* ---------------------------------------------------------------- list-directed value parsing */
/* next list-directed token from *pp (separators: ',' and ' '; '/' ends input). Returns 0 if none.
 * Repeat counts "r*c" are expanded by the caller via *rep. */
static int next_token(const char **pp, char *tok, size_t cap, long *rep) {
  const char *p = *pp;
  while (*p == ' ') p++;
  if (*p == 0 || *p == '/') { *pp = p; return 0; }
  size_t n = 0;
  while (*p && *p != ',' && *p != ' ' && *p != '/') {
    if (n + 1 < cap) tok[n++] = *p;
    p++;
  }
  tok[n] = 0;
  while (*p == ' ') p++;
  if (*p == ',') p++;
  *pp = p;
  *rep = 1;
  char *star = strchr(tok, '*');
  if (star && star != tok) {
    char *e;
    long r = strtol(tok, &e, 10);
    if (e == star && r > 0) { *rep = r; memmove(tok, star + 1, strlen(star + 1) + 1); }
  }
  return 1;
}

/* Fortran real constant: [sign](digits[.digits]|.digits)[(E|D|Q)[sign]digits | sign digits], or inf/nan */
static int parse_real_token(const char *t, double *v) {
  char b[128];
  size_t n = strlen(t);
  if (n == 0 || n >= sizeof b - 2) return 1;
  const char *p = t;
  size_t w = 0;
  if (*p == '+' || *p == '-') b[w++] = *p++;
  if (strncasecmp(p, "inf", 3) == 0 || strncasecmp(p, "nan", 3) == 0) {
    if (strcasecmp(p, "inf") && strcasecmp(p, "infinity") && strncasecmp(p, "nan", 3)) return 1;
    double x = (tolower((unsigned char)p[0]) == 'i') ? INFINITY : NAN;
    *v = (b[0] == '-') ? -x : x;
    return 0;
  }
  int nd = 0;
  while (isdigit((unsigned char)*p)) { b[w++] = *p++; nd++; }
  if (*p == '.') { b[w++] = *p++; while (isdigit((unsigned char)*p)) { b[w++] = *p++; nd++; } }
  if (nd == 0) return 1;
  if (*p) {
    if (strchr("eEdDqQ", *p)) p++;
    else if (*p != '+' && *p != '-') return 1;
    b[w++] = 'e';
    if (*p == '+' || *p == '-') b[w++] = *p++;
    int ne = 0;
    while (isdigit((unsigned char)*p)) { b[w++] = *p++; ne++; }
    if (ne == 0 || *p) return 1;
  }
  b[w] = 0;
  char *e;
  *v = strtod(b, &e);
  return *e != 0;
}

int readin_parse_real(const char *s, double *v) {
  char tok[256];
  long rep;
  const char *p = s;
  if (!next_token(&p, tok, sizeof tok, &rep)) return 1;
  return parse_real_token(tok, v);
}

/* READ(str,'(I8)'): first 8 characters, blanks ignored (BLANK='NULL'), comma terminates the field */
int readin_parse_i8(const char *s, long *v) {
  char f[9];
  size_t n = 0;
  for (; n < 8 && s[n]; n++) f[n] = s[n];
  f[n] = 0;
  char *c = strchr(f, ','); if (c) *c = 0;
  long sign = 1, val = 0;
  int i = 0, seen = 0;
  while (f[i] == ' ') i++;
  if (f[i] == '+' || f[i] == '-') { if (f[i] == '-') sign = -1; i++; }
  for (; f[i]; i++) {
    if (f[i] == ' ') continue;
    if (!isdigit((unsigned char)f[i])) return 1;
    val = val * 10 + (f[i] - '0');
    seen = 1;
  }
  (void)seen;
  *v = sign * val;
  return 0;
}

static int parse_logical_token(const char *t, int *v) {
  const char *p = t;
  if (*p == '.') p++;
  if (*p == 't' || *p == 'T') { *v = 1; return 0; }
  if (*p == 'f' || *p == 'F') { *v = 0; return 0; }
  return 1;
}

/* Fortran count_sep: 1 + number of separators in positions 2..len-1; aborts on leading/trailing separator */
static int count_items(const char *key, const char *s) {
  size_t n = strlen(s);
  if (n && s[0] == ',')
    GVEC_ABORT("InvalidParameterError", "parameter '%s', problem with count separator:  first character should not be a separator!", key);
  int c = 0;
  for (size_t i = 1; i + 1 < n; i++) if (s[i] == ',') c++;
  if (n && s[n - 1] == ',')
    GVEC_ABORT("InvalidParameterError", "parameter '%s', problem with count separator: last character should not be a separator!", key);
  return 1 + c;
}

/* ---------------------------------------------------------------- table output */
static void line_head(const char *key) {
  char k[31];
  char *kt = gvec_strdup(key); rtrim(kt);
  ffmt_A(k, 30, kt);
  free(kt);
  fprintf(OUT, " | %s | ", k);
}
static void line_tail(const char *defmsg) { char d[8]; ffmt_A(d, 7, defmsg); fprintf(OUT, " | %s | \n", d); }
static int is_quiet(int quiet_def, const char *defmsg) { return quiet_def && strstr(defmsg, "DEFAULT") != NULL; }

/* ---------------------------------------------------------------- proposals as text (ConvertToProposalStr) */
static char *prop_int(int v) { char b[16]; ffmt_I(b, 10, v); remove_blanks(b); return gvec_strdup(b); }
static char *prop_real(double v) { char b[32]; ffmt_E(b, 23, 15, v); remove_blanks(b); return gvec_strdup(b); }
static char *prop_intarr(const int *a, int n) {
  char *s = gvec_malloc((size_t)n * 10 + 2), b[16];
  s[0] = 0;
  for (int i = 0; i < n; i++) { ffmt_I(b, 8, a[i]); strcat(s, b); if (i + 1 < n) strcat(s, ","); }
  remove_blanks(s);
  return s;
}
static char *prop_realarr(const double *a, int n) {
  char *s = gvec_malloc((size_t)n * 23 + 2), b[32];
  s[0] = 0;
  for (int i = 0; i < n; i++) { ffmt_E(b, 21, 11, a[i]); strcat(s, b); if (i + 1 < n) strcat(s, ","); }
  remove_blanks(s);
  return s;
}

/* ---------------------------------------------------------------- getters */
char *readin_getstr(const char *key, const char *prop) {
  const char *dm;
  char *v = find_str(key, &dm, prop);
  if (strlen(v) > 512) GVEC_ABORT(NULL, "parameter readin: string of parameter %s does not fit into output string!", key);
  char vf[34];
  line_head(key);
  ffmt_A(vf, 33, v);
  fputs(vf, OUT);
  line_tail(dm);
  return v;
}

int readin_cntstr(const char *key, const int *prop) {
  char *k = gvec_strdup(key);
  lowcase_to_eq(k); remove_blanks(k);
  size_t lk = strlen(k);
  int c = 0;
  for (node *n = first; n; n = n->next)
    if (strncmp(n->s, k, lk) == 0 && n->s[lk] == '=') c++;
  if (c == 0) {
    if (prop) c = *prop;
    else { char m[600]; snprintf(m, sizeof m, "missing necessary parameter '%s'", k); free(k); GVEC_ABORT("MissingParameterError", "%s", m); }
  }
  free(k);
  return c;
}

int readin_getint(const char *key, const int *prop, int quiet_def) {
  const char *dm;
  char *ps = prop ? prop_int(*prop) : NULL;
  char *v = find_str(key, &dm, ps);
  long r;
  if (readin_parse_i8(v, &r)) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v); free(v); free(ps);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected integer, got '= %s'", key, m);
  }
  if (!is_quiet(quiet_def, dm)) { char b[40]; line_head(key); fputs(ffmt_I(b, 33, r), OUT); line_tail(dm); }
  free(v); free(ps);
  return (int)r;
}

double readin_getreal(const char *key, const double *prop, int quiet_def) {
  const char *dm;
  char *ps = prop ? prop_real(*prop) : NULL;
  char *v = find_str(key, &dm, ps);
  double r;
  if (readin_parse_real(v, &r)) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v); free(v); free(ps);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected real, got '= %s'", key, m);
  }
  if (!is_quiet(quiet_def, dm)) { char b[40]; line_head(key); fputs(ffmt_E(b, 33, 5, r), OUT); line_tail(dm); }
  free(v); free(ps);
  return r;
}

int readin_getlogical(const char *key, const int *prop, int quiet_def) {
  const char *dm;
  char *v = find_str(key, &dm, prop ? (*prop ? "T" : "F") : NULL);
  char tok[256]; long rep; const char *p = v;
  int r;
  if (!next_token(&p, tok, sizeof tok, &rep) || parse_logical_token(tok, &r)) {
    fprintf(OUT, " PROBLEM IN READIN OF LINE (logical):\n %s = %s\n", key, v);
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v); free(v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected logical, got '= %s'", key, m);
  }
  if (!is_quiet(quiet_def, dm)) { char b[40]; line_head(key); fputs(ffmt_L(b, 33, r), OUT); line_tail(dm); }
  free(v);
  return r;
}

static void print_array_head(const char *key, const char *what, int n, const char *dm) {
  char a[29], b[8];
  line_head(key);
  fputs(ffmt_A(a, 28, what), OUT);
  fputs(ffmt_I(b, 4, n), OUT);
  fputs(") | ", OUT);
  ffmt_A(b, 7, dm); fputs(b, OUT);
  fputs(" | ", OUT);
}
static void print_array_wrap(int i) {
  if (i > 0 && i % 8 == 0) { fputc('\n', OUT); for (int k = 0; k < 80; k++) fputc(' ', OUT); fputs(" | ", OUT); }
}

/* list-directed read of n integers via CHARACTER(8) tokens and (I8) */
static int read_int_list(const char *v, int n, int *out) {
  const char *p = v;
  char tok[GVEC_MAXLEN];
  long rep = 0;
  int i = 0;
  while (i < n) {
    if (!next_token(&p, tok, sizeof tok, &rep)) return 1;
    if (strlen(tok) > 8) tok[8] = 0; /* CHARACTER(LEN=8) element */
    long x;
    if (readin_parse_i8(tok, &x)) return 1;
    for (long r = 0; r < rep && i < n; r++) out[i++] = (int)x;
  }
  return 0;
}
static int read_real_list(const char *v, int n, double *out) {
  const char *p = v;
  char tok[GVEC_MAXLEN];
  long rep = 0;
  int i = 0;
  while (i < n) {
    if (!next_token(&p, tok, sizeof tok, &rep)) return 1;
    double x;
    if (parse_real_token(tok, &x)) return 1;
    for (long r = 0; r < rep && i < n; r++) out[i++] = x;
  }
  return 0;
}

void readin_getintarray(const char *key, int n, const int *prop, int nprop, int quiet_def, int *out) {
  const char *dm;
  char *ps = prop ? prop_intarr(prop, nprop) : NULL;
  char *v = find_str(key, &dm, ps);
  int cnt = count_items(key, v);
  if (cnt != n) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected integer array of size %8d, got '= %s'", key, n, m);
  }
  if (read_int_list(v, n, out)) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected integer array, got '= %s'", key, m);
  }
  if (!is_quiet(quiet_def, dm)) {
    char b[16];
    print_array_head(key, "Integer array of size (", n, dm);
    for (int i = 0; i < n; i++) { print_array_wrap(i); fputs(ffmt_I(b, 5, out[i]), OUT); }
    fputc('\n', OUT);
  }
  free(v); free(ps);
}

void readin_getrealarray(const char *key, int n, const double *prop, int nprop, int quiet_def, double *out) {
  const char *dm;
  char *ps = prop ? prop_realarr(prop, nprop) : NULL;
  char *v = find_str(key, &dm, ps);
  int cnt = count_items(key, v);
  if (cnt != n) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected real array of size %8d, got '= %s'", key, n, m);
  }
  if (read_real_list(v, n, out)) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected real array, got '= %s'", key, m);
  }
  if (!is_quiet(quiet_def, dm)) {
    char b[16];
    print_array_head(key, "Real array of size (", n, dm);
    for (int i = 0; i < n; i++) { print_array_wrap(i); fputs(ffmt_F(b, 5, 2, out[i]), OUT); }
    fputc('\n', OUT);
  }
  free(v); free(ps);
}

int *readin_getintalloc(const char *key, int *n, const int *prop, int nprop, int quiet_def) {
  const char *dm;
  char *ps = prop ? prop_intarr(prop, nprop) : NULL;
  char *v = find_str(key, &dm, ps);
  *n = count_items(key, v);
  int *out = gvec_malloc(sizeof(int) * (size_t)*n);
  if (read_int_list(v, *n, out)) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected integer array of size %8d, got '= %s'", key, *n, m);
  }
  if (!is_quiet(quiet_def, dm)) {
    char b[16];
    print_array_head(key, "Integer array of size (", *n, dm);
    for (int i = 0; i < *n; i++) { print_array_wrap(i); fputs(ffmt_I(b, 5, out[i]), OUT); }
    fputc('\n', OUT);
  }
  free(v); free(ps);
  return out;
}

double *readin_getrealalloc(const char *key, int *n, const double *prop, int nprop, int quiet_def) {
  const char *dm;
  char *ps = prop ? prop_realarr(prop, nprop) : NULL;
  char *v = find_str(key, &dm, ps);
  *n = count_items(key, v);
  double *out = gvec_malloc(sizeof(double) * (size_t)*n);
  if (read_real_list(v, *n, out)) {
    char m[GVEC_MAXLEN / 4]; snprintf(m, sizeof m, "%s", v);
    GVEC_ABORT("InvalidParameterError", "Problem reading parameter '%s', expected real array of size %8d, got '= %s'", key, *n, m);
  }
  if (!is_quiet(quiet_def, dm)) {
    char b[16];
    print_array_head(key, "Real array of size (", *n, dm);
    for (int i = 0; i < *n; i++) { print_array_wrap(i); fputs(ffmt_F(b, 5, 2, out[i]), OUT); }
    fputc('\n', OUT);
  }
  free(v); free(ps);
  return out;
}
