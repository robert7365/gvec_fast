#!/bin/bash
# Full disassembly of one Fortran routine of the serial reference build to a file (AT&T syntax, relocations included).
#   bash asm_routine.sh <object, e.g. mhd3d_evalfunc.F90.o> <routine name fragment> <out file>
B=${GVEC_F_BUILD:-$HOME/gvec_v151/build_serial}
mkdir -p $HOME/gvec_scratch/asm && cd $HOME/gvec_scratch/asm
[ -f "$1" ] || ar x $B/lib/libGVEC.a "$1"
objdump -dr --no-show-raw-insn "$1" | awk -v r="$2" '/^[0-9a-f]+ <.*>:$/{f=index($0,r)>0} f' > "$3"
wc -l "$3"
grep -c 'vfn\?m[as][a-z0-9]*pd' "$3" | sed 's/^/packed fma instructions: /'
grep -c 'vfn\?m[as][a-z0-9]*sd' "$3" | sed 's/^/scalar fma instructions: /'
