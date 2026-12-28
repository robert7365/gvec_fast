// Minimal sampling profiler for systems without perf (WSL2). LD_PRELOAD it; prints a flat profile at exit.
// Samples the program counter every 2 ms of CPU time (ITIMER_PROF) and resolves it with dladdr.
// Build: gcc -O2 -shared -fPIC -o libsampler.so sampler.c -ldl
// Use:   LD_PRELOAD=./libsampler.so ./gvec_c parameter.ini     (output: sampler.txt in the working directory)
// Symbols of static functions are not visible to dladdr; link the program with -rdynamic to see them.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#include <ucontext.h>

#define MAXS 4000000
static void *pcs[MAXS];
static volatile int ns;

static void handler(int sig, siginfo_t *si, void *uc) {
  (void)sig; (void)si;
  if (ns < MAXS) pcs[ns++] = (void *)((ucontext_t *)uc)->uc_mcontext.gregs[REG_RIP];
}

typedef struct { const char *lib, *sym; int n; } ent;
static int cmp(const void *a, const void *b) { return ((const ent *)b)->n - ((const ent *)a)->n; }

static void report(void) {
  struct itimerval z = {{0, 0}, {0, 0}};
  setitimer(ITIMER_PROF, &z, NULL);
  int n = ns;
  ent *e = calloc(n + 1, sizeof *e);
  int ne = 0;
  for (int i = 0; i < n; i++) {
    Dl_info d;
    const char *lib = "?", *sym = "?";
    if (dladdr(pcs[i], &d)) {
      lib = d.dli_fname ? strrchr(d.dli_fname, '/') : NULL;
      lib = lib ? lib + 1 : (d.dli_fname ? d.dli_fname : "?");
      sym = d.dli_sname ? d.dli_sname : "?";
    }
    int k;
    for (k = 0; k < ne; k++) if (e[k].sym == sym || (!strcmp(e[k].sym, sym) && !strcmp(e[k].lib, lib))) break;
    if (k == ne) { e[ne].lib = strdup(lib); e[ne].sym = strdup(sym); ne++; }
    e[k].n++;
  }
  qsort(e, ne, sizeof *e, cmp);
  const char *outp = getenv("GVEC_SAMPLER_OUT"); /* absolute path, for programs that change directory */
  char p1[4096], p2[4096];
  snprintf(p1, sizeof p1, "%s", outp ? outp : "sampler.txt");
  snprintf(p2, sizeof p2, "%s.raw", outp ? outp : "sampler");
  FILE *f = fopen(p1, "w");
  if (!f) return;
  fprintf(f, "samples %d (%.1f s CPU)\n", n, n * 0.002);
  // per-library totals
  for (int i = 0; i < ne; i++) {
    int tot = 0;
    if (!e[i].lib) continue;
    for (int j = i; j < ne; j++) if (e[j].lib && !strcmp(e[j].lib, e[i].lib)) { tot += e[j].n; if (j != i) { free((void *)e[j].lib); e[j].lib = NULL; } }
    fprintf(f, "LIB %-34s %7.2f s %5.1f %%\n", e[i].lib, tot * 0.002, 100.0 * tot / n);
  }
  fprintf(f, "---\n");
  for (int i = 0; i < ne && i < 60; i++)
    fprintf(f, "%6.2f s %5.1f %%  %s\n", e[i].n * 0.002, 100.0 * e[i].n / n, e[i].sym);
  fclose(f);
  /* raw module offsets of samples outside shared libraries (static functions have no dynamic symbol):
   * resolved afterwards with nm by tools/p5_resolve.py */
  FILE *r = fopen(outp ? p2 : "sampler_raw.txt", "w");
  if (r) {
    for (int i = 0; i < n; i++) {
      Dl_info d;
      /* only the GVEC library and the gvec_c program: other modules without ".so" in the name (the python
       * interpreter) were resolved against the GVEC symbols by p5_resolve.py and showed up as "_fini" */
      if (!dladdr(pcs[i], &d) || !d.dli_fname) continue;
      const char *bn = strrchr(d.dli_fname, '/');
      bn = bn ? bn + 1 : d.dli_fname;
      if (strstr(bn, "libgvec_c") || strcmp(bn, "gvec_c") == 0)
        fprintf(r, "%lx\n", (unsigned long)((char *)pcs[i] - (char *)d.dli_fbase));
    }
    fclose(r);
  }
}

__attribute__((constructor)) static void start(void) {
  struct sigaction sa;
  memset(&sa, 0, sizeof sa);
  sa.sa_sigaction = handler;
  sa.sa_flags = SA_SIGINFO | SA_RESTART;
  sigaction(SIGPROF, &sa, NULL);
  struct itimerval t = {{0, 2000}, {0, 2000}};
  setitimer(ITIMER_PROF, &t, NULL);
  atexit(report);
}
