# Design: C port of `readintools.F90` (parameter file parser)

Sources: `upstream/src/globals/readintools.F90` (read fully), `upstream/src/globals/cla.F90` and `upstream/src/gvec.F90` (file name only), `MAXLEN` from `globals.F90`.
Statements below come from reading the source. Anything about gfortran runtime behaviour that was not verified by running it is marked **[verify]** and repeated in section 7.

## 0. How the parameter file name is obtained
- `gvec.F90`: `cla_init`, then `cla_posarg_register('parameterfile', ..., cla_char, '')` and `cla_posarg_register('statefile', ...)`, then `cla_validate('gvec')`, `cla_get('parameterfile', f_str)`.
- Command line: `gvec [-h|--help] parameter.ini [statefile]`. Positional arguments must not be mixed with `-key value` pairs. More than 2 positional arguments gives "Too many positional arguments found!" and `stop 5`.
- An empty `parameterfile` triggers `cla_help`. A statefile argument turns on restart.
- `rungvec(parameterfile)` then calls `FillStrings(ParameterFile)`. `gvec_post` uses `GET_COMMAND_ARGUMENT(1,...)` instead. The pygvec wrapper passes the name directly.
- The port needs only: argv[1] = file name (use `-h` as a flag), argv[2] = optional restart file.
- `FillStrings` copies the name into `CHARACTER(300)`, so names longer than 300 characters are truncated.

## 1. File reading (`FillStrings`)
Constants: `MAXLEN = 16384`. Reading happens once; if `ReadInDone` is true the call returns immediately.

Prints (stdout, list-directed, so one leading blank): ` | Reading from file "<name>":` **[verify exact spacing]**. `enter_subregion("read-parameterfile")` may also print (see 7).

Errors:
- Missing file: abort "parameter file '<name>' file does not exist." (TypeInfo FileNotFoundError).
- Open failure: abort "Could not open parameter file '<name>'.".

Pass 1 reads all lines. Each line is read with `(A)` into a `CHARACTER(MAXLEN)`, so a line is silently truncated to 16384 characters. The last line without a trailing newline still counts. An empty file gives 0 lines.

Per line, in this exact order:
1. Cut at the first `!` (everything from `!` on is dropped).
2. Cut at the first `#`.
3. `remove_blanks`: delete every space character (' ' only). Tabs and `\r` are **not** removed. A CRLF file therefore leaves `\r` at the end of the value.
4. Delete every `(/` and every `/)` substring.
5. `LowCase`: lowercase A-Z only up to (not including) the first `=`. If the line has no `=`, the whole line is lowercased. The value part keeps its case.
6. Keep the line only if `LEN_TRIM > 2`. Shorter lines are dropped. This includes a legitimate 2-character entry such as `x=` and any blank or comment-only line. Kept lines are appended to a linked list in file order.

Continuation (after all lines are processed):
- Walk the list. If a stored line contains `&` anywhere, it becomes `text_before_first_&` + the next list entry. The next entry is deleted, and the same entry is re-tested. This chains over several lines.
- Text after the `&` on the same line is discarded.
- Comment-only or blank lines were already dropped. A continuation therefore joins the next *kept* line, not the physically next line.
- The next kept line has already had its own `!`, blanks and case treatment, and is lowercased entirely if it has no `=`. A continued string value is therefore lowercased. A continued array value is unaffected, except that `D`/`E` exponents become lowercase.
- If the `&` is on the last kept line, `Str2` is NULL and the Fortran program crashes (undefined). The port should abort with a clear error.

Length check: after merging, any entry with `LEN_TRIM == MAXLEN` aborts with "parameter file readin: Line of input file might be longer than MAXLEN." (IntInfo=16384).

No include files, no sections, no quoting rules. Quotes are ordinary characters. `!` or `#` inside a string value cuts the line.

## 2. Key/value storage and lookup
- Storage: a doubly linked list of strings of the form `key=value`. The key is lowercased and blank-free. The value is blank-free with its original case. A line like `a=b=c` stores `a=b=c`.
- Lookup (`FindStr`, `CNTSTR`): the requested key is lowercased (up to `=`, which the key does not contain) and its blanks are removed. An entry matches if `INDEX(entry, key//'=') == 1`, meaning the entry starts with `key=`. This is an exact key match, because `=` terminates the key. Matching is case-insensitive for keys only.
- Indexed keys such as `X1_b_cos( 1;-15)` normalise to `x1_b_cos(1;-15)`. Both the file and the code side are normalised the same way, so `X1_b_cos(1; -15)` and `x1_b_cos(1;-15)` are equal. The printed key in the table is the code-side `Key` as written, not lowercased and not blank-removed.
- Repeated keys: the **first** entry in file order wins. `FindStr` deletes the matched entry. A second occurrence stays in the list, so a later `GET` of the same key returns it. At finalize, an unread second occurrence is reported as ignored. `CNTSTR` counts matching entries without deleting them.
- Value extraction: `replace(entry, key//'=', "")` removes **every** occurrence of `key=` in the entry, not only the prefix. This is a quirk. Example: `a=1a=2` gives `12`. Copy this behaviour or flag it.
- If the stored value is longer than the output string (`LEN(Str)`), abort "parameter readin: string of parameter <key> does not fit into output string!".
- `CNTSTR(Key[,Proposal])`: counts entries `key=`. If 0, it returns Proposal, or aborts "missing necessary parameter '<key>'" (MissingParameterError). It prints nothing.
- Missing key without Proposal: abort "missing necessary parameter '<lowercase key>'" (MissingParameterError).

## 3. Value parsing per GET routine
All routines: `FindStr(Key, HelpStr, DefMsg[, ProposalStr])`. `DefMsg='*CUSTOM'` if found. If not found and a Proposal exists, `HelpStr = ProposalStr` and `DefMsg='DEFAULT'`, unless the first character of the proposal string is `@`, in which case it stays `*CUSTOM`. `quiet_def_in=.true.` suppresses the print line only when `DefMsg` contains DEFAULT. (Parsing and abort checks still run.)

The proposal is converted to text and then re-parsed, so defaults pass through the same text round trip:

| type | proposal text | note |
|---|---|---|
| logical | `T` or `F` | |
| int | `I10`, blanks removed | |
| real | `E23.15`, blanks removed, e.g. `0.100000000000000E+01` | 16 significant digits, so the parsed default may differ by 1 ulp from the C double. The port must format with `%.15E` and re-parse. |
| int array | `I8` joined by `,` | |
| real array | `E21.11` joined by `,` | 12 significant digits, lossy. Same approach: format `%.11E`, re-parse. |

Signatures (Fortran, with the C analogues in section 5):
- `GETSTR(Key[,Proposal]) -> CHARACTER(512)`. No parsing: returns the value text, case preserved, blank-free. Raw proposal (not converted).
- `GETINT(Key[,Proposal][,quiet_def_in])`: `READ(HelpStr,'(I8)')`.
  - Only the first 8 characters are read. `123456789` silently gives `12345678`. **[verify]**
  - An empty value gives 0. **[verify]**
  - `1.5` or `abc` aborts with "Problem reading parameter '<key>', expected integer, got '= <HelpStr>'" (InvalidParameterError).
- `GETREAL`: list-directed `READ(HelpStr,*)`. It accepts `1`, `1.`, `.5`, `1e3`, `1d3`, `1.0D-3`, `+`/`-` signs, `inf`/`nan` and `r*c` repeat forms. It stops at the first `,`, `/` or blank, so `1.0,2.0` returns 1.0 and trailing text after `,` is ignored. An empty value gives an I/O error (EOF). Error: "expected real, got '= ...'".
- `GETLOGICAL`: list-directed read of a logical. Accepts `T`, `F`, `.true.`, `.false.`, `true`, `false` (any case) **[verify the exact accepted token set]**. On error it first prints ` PROBLEM IN READIN OF LINE (logical):` and ` <key> = <HelpStr>` (list-directed lines) and then aborts "expected logical, got '= ...'".
- `GETINTARRAY(Key,n[,Proposal])`:
  - `count_sep`: n_found = 1 + commas in positions 2..len-1. It aborts "problem with count separator: first character should not be a separator!" or "last character should not be a separator!". An empty value is undefined (out-of-range access).
  - If n_found != n, abort "expected integer array of size <n>, got '= ...'".
  - Then `READ(HelpStr,*) tmpstrarray(n)` with `CHARACTER(8)` elements. Each token is truncated to 8 characters and parsed with `(I8)`. Failure: "expected integer array, got '= ...'".
  - `1,,3` leaves an element undefined (null value).
  - A `/` ends the read early and leaves the remaining elements uninitialised.
- `GETREALARRAY(Key,n[,Proposal])`: the same count check, then `READ(HelpStr,*) array`. Errors: "expected real array of size <n>, got ..." or "expected real array, got ...".
- `GETINTALLOCARRAY(Key,arr,n[,Proposal])`, `GETREALALLOCARRAY`: n = 1 + count_sep (no size check). Allocate, then read as above. The error message on failure includes the size.
- The `(/ ... /)` array syntax is already stripped at file read. The code-side proposal arrays use commas only.

### stdout line per parameter (SWRITE: root process only)
Format: `' | '` + key(a30) + `' | '` + value(a33 / i33 / e33.5 / l33) + `' | '` + defmsg(a7) + `' | '`.
- `a30` with `TRIM(Key)`: right-justified (left-padded with blanks) if shorter than 30. If longer, the **leftmost** 30 characters are printed.
- `GETSTR` value: `a33` with `TRIM(GetStr)`, the same rules (right-justified, truncated to the first 33 characters).
- `GETINT`: `i33`, right-justified.
- `GETREAL`: `e33.5`, e.g. `0.10000E+01`, `-0.12346E-03`, `0.00000E+00`. Exponents of 3 digits print as `0.10000+100`. Right-justified, 33 wide.
- `GETLOGICAL`: `l33`, which is 32 blanks followed by `T` or `F`.
- DefMsg: `DEFAULT` or `*CUSTOM`, both 7 characters.
- Array lines (non-advancing): `' | '`, key(a30), `' | '`, `'Integer array of size ('` (or `'Real array of size ('`) in `a28`, right-justified, `i4` n, `') | '` in `a4`, defmsg(a7), `' | '`. Then elements: ints use `i5` and reals use `f5.2`, with **no separators**. After every 8 elements a newline is written, followed by `a80` of blanks + `' | '`. The line ends with a final newline.
  - `f5.2` prints `*****` for values >= 100 or <= -10. `i5` prints `*****` when wider than 5 digits.
- If `quiet_def` applies, nothing is printed.

## 4. Unused parameters and other checks
- `FinalizeReadIn` calls `IgnoredStrings` only if the list is non-empty. `IgnoredStrings` can also be called directly (`gvec_post`, `pygvec`).
- Output:
```
------...------   (132 '-')
 THE FOLLOWING INI-FILE PARAMETERS WERE IGNORED:
 |- <stored entry>      (' |- ' + entry; entry lowercased key, blanks removed, value case preserved)
------...------   (132 '-')
```
  The entries are printed in file order and deleted as they are printed.
- Other checks (all abort): missing file, open failure, line length, missing parameter, proposal too long, stored string too long, read errors, `count_sep`.
- Unknown keys (never requested) are never an error; they only appear in the ignored list.
- `abort(__STAMP__, msg, TypeInfo=...)` formatting lives in `globals.F90` and is not part of this scope (see 7).

## 5. C design

```c
// readin.h
typedef struct rl_node { char *s; struct rl_node *prev,*next; } rl_node;
int   readin_fill(const char *file);          // = FillStrings; returns 0 or aborts
char *readin_getstr(const char *key,const char *prop); // prop==NULL: required
int   readin_getint(const char *key,const int *prop,int quiet);
double readin_getreal(const char *key,const double *prop,int quiet);
int   readin_getlogical(const char *key,const int *prop,int quiet);
int   readin_getintarray(const char *key,int n,const int *prop,int nprop,int quiet,int *out);
int   readin_getrealarray(const char *key,int n,const double *prop,int nprop,int quiet,double *out);
int*  readin_getintalloc(const char *key,int *n,const int *prop,int nprop,int quiet);
double* readin_getrealalloc(...);
int   readin_cntstr(const char *key,const int *prop);
void  readin_ignored(void);     // IgnoredStrings
void  readin_finalize(void);
```
Implementation notes:
1. Read the file whole with `fopen "rb"` and split on `\n` (do not strip `\r`; gfortran does not either on Linux **[verify on the platform used]**). Truncate each line to 16384 characters.
2. Apply steps 1-6 of section 1 per line, with a string buffer of 16384+1. Keep entries as a singly or doubly linked list or an array with a `deleted` flag. First-match-wins with deletion preserves the Fortran behaviour.
3. `find_str`: normalise the key (lowercase, remove spaces). Scan for a prefix match `key=`. On a match, remove all `key=` occurrences from the entry (same loop as `replace`), copy the value, delete the entry. The result is returned with `defmsg`.
4. Default text conversion: `snprintf("%10d")`, `"%.15E"` (convert the exponent to Fortran `E23.15` layout: `0.d...E+xx`, i.e. mantissa in [0.1,1), so write a helper `fmt_E(w,d)`), `"%.11E"` likewise. Remove spaces. Parse the result through the same parser as file values.
5. Parsers:
   - `parse_i8`: take the first 8 characters of the value (pad with blanks), strip trailing blanks, accept `[+-]?digits` only (an all-blank field gives 0), otherwise error.
   - `parse_real_list`: emulate list-directed read of the first token (terminators `,`, `/`, space, end), accepting Fortran real syntax including `d`/`D` exponents, `+-` exponent without letter, `inf`/`nan`, `r*c`. Convert `d` to `e` and use `strtod` on the validated token. Empty token is an error.
   - `parse_logical`: first token, optional leading `.`, then `t`/`f` plus optional rest (`rue`/`alse`), case-insensitive.
   - Arrays: `count_sep` as is. Tokenise on `,` (truncate int tokens to 8 characters), parse each. Mimic the early `/` termination only if tests show it matters.
6. Printing: `printf(" | %30.30s | ...")` does not truncate left-justified the same way. Use helper `pr_a(w, s)`: if `len>=w` emit the first `w` characters, else pad on the left. Value formats: `%33d`, helper `fmt_e33_5`, `%33c` of T/F padded as 32 blanks+char. Overflow of `i5`/`f5.2` prints `*****`.
7. Real `e33.5`: use `%.4E`, then rewrite as `0.dddddE±xx` (shift the decimal point: mantissa digits d.dddd -> 0.ddddd, exponent+1). Zero prints `0.00000E+00`. A 3-digit exponent prints as `0.10000+100`.
8. Output goes through one `out(fmt,...)` so rank/verbosity can be added later (SWRITE = root only).
9. Error path: a single `rl_abort(type,msg)` that prints the same message text as Fortran and exits non-zero (match `abort` format once known).

## 6. Test cases (compare against the Fortran binary using `tools/compare.py` / `run_ref.sh`)
1. Comments: `a=1 ! c`, `# c`, line starting with `!`, `!` in the middle of a string value.
2. Blanks and tabs: `A = 1`, `a\t=1` (tab not removed, so the key is never found and appears in the ignored list).
3. Key case: `NFP=3` vs `Nfp`; value case for GETSTR (`name=Hello`) and for `T`/`.True.`.
4. Repeated key: `a=1` then `a=2`; read once (first wins, the second is reported ignored), read twice (the second GET returns 2).
5. Indexed keys: `X1_b_cos( 1;-15)=0.5` and `x1_b_cos(1; -15)=...`.
6. Short lines: `x=` (dropped), `ab=` (kept, empty value; GETINT gives 0?).
7. Continuation: `a=1,2,&` + `3,4`; with a comment/blank line between; double `&&`; text after `&`; `&` on the last line (Fortran crash); continued string value case.
8. `(/1,2,3/)` and `(/ 1 , 2 /)` forms for int and real arrays; lone `/` in a value.
9. Reals: `1`, `1.`, `.5`, `1e3`, `1d3`, `1.0D-3`, `-0`, `1,2`, `abc`, empty, `inf`, `nan`, `2*3`.
10. Ints: `+5`, `-5`, `1.5`, `123456789`, `1e3`, empty, `5,6`.
11. Logicals: `T F t f .true. .FALSE. true false 1 0 yes tx`.
12. Arrays: wrong count (too few/many), leading comma, trailing comma, empty, `1,,3`, 9 and 17 elements (line wrapping at 8), values causing `*****` in `f5.2`/`i5`, int tokens longer than 8 characters.
13. Defaults: scalar real default `0.1` (to check the `E23.15` round trip against exact double), `1/3`, real array defaults, `@`-prefixed GETSTR default, `quiet_def_in`.
14. Long key (>30 chars) and long string value (>33 chars) in the table output; string value of exactly 512 chars and over.
15. Unused parameters block with 0, 1 and several entries; entry that has no `=`.
16. Line of exactly 16384 and over characters; CRLF file; empty file; missing file; file without trailing newline.
17. A value with `key=` repeated inside (`a=1a=2`).
18. `CNTSTR` with repeated keys, with and without Proposal; missing required key.

## 7. Open questions
1. The exact accepted token set of gfortran list-directed logical reads (`tx`, `tr`, `.t`, `1`), and of real reads (`inf`, `nan`, `2*3`, `1.0e`, `+`-exponent forms). Test with the pinned compiler flags.
2. `I8` read of an empty value and of strings longer than 8 characters: confirm the 0 and truncation behaviour.
3. Exact format of list-directed output (`WRITE(*,*) 'a','b'` spacing) for the `| Reading from file` line and the logical error lines.
4. What `enter_subregion`/`exit_subregion` print (and whether timing text appears in stdout), and the `SWRITE` macro (`defines.FPP`): whether it adds anything beyond `IF(MPIroot) WRITE`.
5. The `abort` message layout (`globals.F90`, `__STAMP__`, TypeInfo) and the exit code.
6. Behaviour of the `&` continuation at the last entry (null pointer): the original crashes. Should the C port abort cleanly?
7. Platform line endings (CRLF): does the pinned workflow only run on Linux/WSL?
8. Empty-value arrays and `1,,3`: undefined in Fortran. Decide to abort or to copy the uninitialised behaviour (recommend abort with a message).
9. Whether any caller reads the same key after the first read intentionally (relying on the repeated-key behaviour in section 2).
10. Where `IgnoredStrings` vs `FinalizeReadIn` is called in `rungvec` (affects when the ignored block appears).
