#ifndef GVEC_READIN_H
#define GVEC_READIN_H
/* Port of MODgvec_ReadInTools (src/globals/readintools.F90, GVEC v1.5.1).
 * Same parsing rules, same first-match-wins-and-delete lookup, same default (proposal) round trip
 * through text, same table lines on gvec_out. See docs/design_readintools.md. */

void readin_fill(const char *inifile);        /* FillStrings; no-op if already done */
void readin_ignored(void);                     /* IgnoredStrings: print and delete remaining entries */
void readin_finalize(void);                    /* FinalizeReadIn */
int readin_done(void);

/* Getters. prop == NULL means "no proposal" (missing key aborts with MissingParameterError).
 * quiet_def: do not print the table line if the default was used. */
char *readin_getstr(const char *key, const char *prop);            /* returns malloc'd string */
int readin_getint(const char *key, const int *prop, int quiet_def);
double readin_getreal(const char *key, const double *prop, int quiet_def);
int readin_getlogical(const char *key, const int *prop, int quiet_def);
void readin_getintarray(const char *key, int n, const int *prop, int nprop, int quiet_def, int *out);
void readin_getrealarray(const char *key, int n, const double *prop, int nprop, int quiet_def, double *out);
int *readin_getintalloc(const char *key, int *n, const int *prop, int nprop, int quiet_def);       /* malloc'd */
double *readin_getrealalloc(const char *key, int *n, const double *prop, int nprop, int quiet_def); /* malloc'd */
int readin_cntstr(const char *key, const int *prop);

/* Low-level helpers, exposed for tests */
int readin_parse_real(const char *s, double *v);   /* list-directed read of the first value; 0 on success */
int readin_parse_i8(const char *s, long *v);       /* formatted (I8) read; 0 on success */

#endif
