#!/bin/bash
# TOOLIK_N runs: copy of runTC.sh with ledgerTN.py and the 0.30 cap; + S NAME = sp 200 continuation (mk_tcn.py spc).
cd /home/ejafarov/tem-dev/hg_t2; T=$PWD; B=${BINP:-$T/bins/binT3}; export T B
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedTN=$(python3 src/toolik_c/ledgerTN.py)" >> PROGRESS.md; }
cap() { u=$(python3 src/toolik_c/ledgerTN.py); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.30 else 1)" || { echo "STOP cap: used $u + $1 > 0.30"; L "TOOLIK_N STOP cap before $2"; exit 9; }; }
rs() { local d=$1 a=$2 lim=$3 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
A() { rs sites2/TC_$1_A "-p 100 -e 1000 -s 0 -t 0 -n 0" 900; }
BC() { rs sites2/TC_$1_B$2 "-p 0 -e 0 -s 15 -t 0 -n 0" 300 && rs sites2/TC_$1_C$2 "-p 0 -e 0 -s 0 -t 75 -n 0" 600; }
set1() { A $1 || return; BC $1 p; }
S() { rs sites2/TC_$1_S "-p 0 -e 0 -s 200 -t 0 -n 0" 900; }
LBL=$1; shift; L "TOOLIK_N chain $LBL start (bin $(md5sum $B | cut -c1-8))"
for x in "$@"; do eval "$x"; done
python3 src/toolik_c/ledgerTN.py --append "chain $LBL" > /dev/null; L "TOOLIK_N chain $LBL done"; echo TNDONE $LBL
