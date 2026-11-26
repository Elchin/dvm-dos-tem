#!/bin/bash
# NLOSS runs: runNL.sh LABEL BIN "S NAME" ... ; sp N-year continuations (default 200), ledgerNL cap 0.30.
cd /home/ejafarov/tem-dev/hg_t2; T=$PWD; LBL=$1; B=$2; shift 2; export T B
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedNL=$(python3 src/nloss/ledgerNL.py)" >> PROGRESS.md; }
cap() { u=$(python3 src/nloss/ledgerNL.py); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.30 else 1)" || { echo "STOP cap: used $u + $1 > 0.30"; L "NLOSS STOP cap before $2"; exit 9; }; }
rs() { local d=$1 a=$2 lim=$3 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
C() { cap 0.015 $1; rs sites2/$1 "-p 0 -e 0 -s 0 -t 75 -n 0" 900; }
S() { cap 0.02 $1; rs sites2/$1 "-p 0 -e 0 -s ${2:-200} -t 0 -n 0" 900; }
L "NLOSS chain $LBL start (bin $(md5sum $B | cut -c1-8))"
for x in "$@"; do eval "$x" & done; wait
python3 src/nloss/ledgerNL.py --append "chain $LBL" > /dev/null; L "NLOSS chain $LBL done"; echo NLDONE $LBL
