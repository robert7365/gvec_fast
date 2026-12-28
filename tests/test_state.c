/* Round trip: read each state file given on the command line, write it again, byte-compare. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "statefile.h"

static int same_bytes(const char *a, const char *b) {
  FILE *fa = fopen(a, "rb"), *fb = fopen(b, "rb");
  if (!fa || !fb) return 0;
  int ok = 1, ca, cb;
  long pos = 0;
  do { ca = fgetc(fa); cb = fgetc(fb); if (ca != cb) { ok = 0; break; } pos++; } while (ca != EOF);
  if (!ok) printf("   first difference at byte %ld\n", pos);
  fclose(fa); fclose(fb);
  return ok;
}

int main(int argc, char **argv) {
  int bad = 0;
  for (int i = 1; i < argc; i++) {
    gvec_state_file st;
    gvec_statefile_read(argv[i], &st);
    const char *tmp = "/tmp/gvec_c_state_roundtrip.dat";
    gvec_statefile_write(tmp, &st);
    int ok = same_bytes(argv[i], tmp);
    char name[512];
    gvec_statefile_name(name, sizeof name, "X", st.outputLevel, st.fileID);
    /* files renamed by the python package (*_State_final.dat) cannot match the Fortran name pattern */
    int renamed = strstr(argv[i], "_State_final") != NULL;
    int name_ok = renamed || strstr(argv[i], name + 1) != NULL;
    printf("%s %s (nElems %d, modes %d/%d/%d, nbase %d) name-check %s\n", ok ? "OK  " : "FAIL", argv[i], st.nElems,
           st.base[0].modes, st.base[1].modes, st.base[2].modes, st.base[0].nbase,
           renamed ? "skipped (renamed copy)" : (name_ok ? "ok" : "MISMATCH"));
    bad += !ok || !name_ok;
    gvec_statefile_free(&st);
  }
  printf("%d files, %d failures\n", argc - 1, bad);
  return bad != 0;
}
