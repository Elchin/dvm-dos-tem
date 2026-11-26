#!/bin/bash
# NCYCLE runs (binT3 = the T3K / TOOLIK_C binary unless BINP; hard cap 0.45 core-h via src/ncycle/ledgerNC.py; <= 4 processes).
# usage: runNC.sh LABEL 'cmd1' 'cmd2' ...   functions: arm NAME (NC_NAME_S sp 200 -> new restart copy -> NC_NAME_C tr 75)
cd /home/ejafarov/tem-dev/hg_t2; T=$PWD; B=${BINP:-$T/bins/binT3}; export T B
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedNC=$(python3 src/ncycle/ledgerNC.py)" >> PROGRESS.md; }
cap() { u=$(python3 src/ncycle/ledgerNC.py); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.45 else 1)" || { echo "STOP cap: used $u + $1 > 0.45"; L "NCYCLE STOP cap before $2"; exit 9; }; }
rs() { local d=$1 a=$2 lim=$3 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
arm() { rs sites2/NC_$1_S "-p 0 -e 0 -s 200 -t 0 -n 0" 900 || return
  [ -f sites2/NC_$1_S/output/restart-sp.nc ] || { echo "no restart-sp $1"; return; }
  [ -e sites2/NC_$1_C/restart_in/restart-sp.nc ] && { echo "restart exists $1"; return; }
  cp sites2/NC_$1_S/output/restart-sp.nc sites2/NC_$1_C/restart_in/restart-sp.nc   # new copy
  rs sites2/NC_$1_C "-p 0 -e 0 -s 0 -t 75 -n 0" 600; }
LBL=$1; shift; L "NCYCLE chain $LBL start (bin $(md5sum $B | cut -c1-8))"
for x in "$@"; do eval "$x"; done
python3 src/ncycle/ledgerNC.py --append "chain $LBL" > /dev/null; L "NCYCLE chain $LBL done"; echo NCDONE $LBL
