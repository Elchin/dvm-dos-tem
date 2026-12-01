#!/bin/bash
# cpu92.sh PHASE NAME CMD... : run CMD, book user+sys CPU into out/N2_T_R92_<PHASE>_<NAME>.time (refuses to overwrite)
f=/home/ejafarov/tem-dev/hg_t2/out/N2_T_R92_$1_$2.time; shift 2; [ -e $f ] && { echo "time exists $f"; exit 4; }
/usr/bin/time -f "%U %S" -o $f.t "$@"; rc=$?; python3 -c "import sys;t=open(sys.argv[1]).read().split()[-2:];open(sys.argv[2],'w').write('WALL=%.2f user+sys CPU s\n'%(float(t[0])+float(t[1])))" $f.t $f; mkdir -p /home/ejafarov/tem-dev/hg_t2/out/_aside_t; mv $f.t /home/ejafarov/tem-dev/hg_t2/out/_aside_t/; echo "$(basename $f) $(cat $f)"; exit $rc
