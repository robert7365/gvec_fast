/* gvec_c command line, same positional arguments as the Fortran executable: gvec_c parameterfile [statefile] */
#include <stdio.h>
#include <string.h>
#include "gvec_run.h"
#include "gvec_util.h"

static void usage(void) {
  printf(" General usage:\n   gvec_c parameterfile statefile\n"
         " Positional arguments:\n"
         " parameterfile:  path/filename of GVEC input parameter file [MANDATORY]\n"
         " statefile: path/filename of a GVEC State. if provided, a restart from this State is done  [OPTIONAL]\n");
}

int main(int argc, char **argv) {
  if (argc < 2 || !strcmp(argv[1], "-h") || !strcmp(argv[1], "--help")) {
    usage();
    if (argc < 2) printf("  ==> input parameter filename is MANDATORY must be specified as first positional argument!!!\n");
    return argc < 2 ? 1 : 0;
  }
  if (argc > 3) { printf("Too many positional arguments found!\n"); return 5; }
  gvec_enter_subregion("startup");
  gvec_exit_subregion("startup");
  return gvec_run(argv[1], argc == 3 ? argv[2] : NULL);
}
