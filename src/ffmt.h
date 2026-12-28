#ifndef GVEC_FFMT_H
#define GVEC_FFMT_H
/* Fortran (gfortran) compatible formatted output of numbers.
 * All functions write exactly w characters plus a terminating NUL into buf (size >= w+1)
 * and return buf. On overflow the field is filled with '*', as Fortran does. */

/* Ew.d : [-]0.<d digits>E<sign><2 digits>, or [-]0.<d digits><sign><3 digits> for |exponent| > 99.
 * Right-justified in w columns; the leading '0' is dropped if the field would otherwise not fit. */
char *ffmt_E(char *buf, int w, int d, double x);
/* Iw : right-justified integer. */
char *ffmt_I(char *buf, int w, long v);
/* Iw.m : at least m digits (leading zeros), right-justified in w columns. */
char *ffmt_Im(char *buf, int w, int m, long v);
/* Fw.d : fixed point, right-justified; leading zero dropped if needed to fit. */
char *ffmt_F(char *buf, int w, int d, double x);
/* Lw : w-1 blanks and T or F. */
char *ffmt_L(char *buf, int w, int v);
/* Aw for a string: if len >= w the leftmost w characters, else right-justified (left blank padded). */
char *ffmt_A(char *buf, int w, const char *s);

#endif
