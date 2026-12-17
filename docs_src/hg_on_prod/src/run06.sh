#!/bin/bash
# HG_ON_PROD item 1: run cal06 arms. usage: run06.sh NPAR ARM:PROTO[:kinds] ...   (NEQ env = eq years for F, default 50)
B=${BINP:-/home/ejafarov/tem-dev/hg_on_prod/bins/binHP}; C=/home/ejafarov/tem-dev/hg_on_prod/cal06; NEQ=${NEQ:-50}
export LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
one() { local a=$1 p=$2 k=${3:-proxy}; t0=$(date +%s)
  for kind in ${k//,/ }; do
    if [ "$p" = F ]; then (cd $C/${a}_${kind}_A && $B -f config.js -l fatal -p 10 -e $NEQ -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log); fi
    (cd $C/${a}_${kind}_sp && $B -f config.js -l fatal -p 0 -e 0 -s 15 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
    (cd $C/${a}_${kind}_tr && $B -f config.js -l fatal -p 0 -e 0 -s 0 -t 75 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
  done; echo "$a WALL=$(( $(date +%s) - t0 ))" >> $C/times.txt; }
export -f one; export B C NEQ
N=$1; shift; printf '%s\n' "$@" | xargs -P $N -I{} bash -c 'IFS=: read a p k <<< "{}"; one $a $p $k'
echo RUN06DONE
