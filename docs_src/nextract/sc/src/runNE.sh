#!/bin/bash
# NEXTRACT test plan runs, <= 4 processes, hard cap 0.27 core-h (src/nextract/ledgerNE.py).
# usage: runNE.sh STAGE  (1 = off identities, 2 = on arms)
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29SC; BH=$T/bins/binNXSC; H=$T/wt/tests/regression; M=src/nextract/mk_ne.py
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedNE=$(python3 src/nextract/ledgerNE.py)" >> PROGRESS.md; }
cap() { u=$(python3 src/nextract/ledgerNE.py); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.27 else 1)" || { echo "STOP cap: used $u + $1 > 0.27"; L "NEXTRACT STOP cap before $2"; exit 9; }; }
rs() { local B=$1 d=$2 a=$3 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 300 $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
hgarm() { rs $BH sites2/NE_$1_S "-p 0 -e 0 -s 200 -t 0 -n 0" || return
  [ -f sites2/NE_$1_S/output/restart-sp.nc ] || { echo "no restart-sp $1"; return; }
  [ -e sites2/NE_$1_C/restart_in/restart-sp.nc ] && { echo "restart exists $1"; return; }
  cp sites2/NE_$1_S/output/restart-sp.nc sites2/NE_$1_C/restart_in/restart-sp.nc   # new copy
  rs $BH sites2/NE_$1_C "-p 0 -e 0 -s 0 -t 75 -n 0"; }
export -f rs hgarm; export T BH
NF="HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed"
if [ "$1" = 1 ]; then
  cap 0.075 "stage 1"; L "NEXTRACT stage 1 start (binP29SC $(md5sum < $BP | cut -c1-8), binNXSC $(md5sum < $BH | cut -c1-8))"
  J=out/NE_jobs1.txt; : > $J
  for c in $NF; do python3 $M prod OFF $c > /dev/null || exit 3; echo "$BP $T/cs_ne/OFF/$c $T/out/NE_OFF/$c" >> $J; done
  python3 $M hg off '{"soil_giveup_diag": 1}' > /dev/null || exit 3
  ( hgarm off ) & 
  xargs -P 3 -L 1 python3 $H/run_case.py < $J > out/NE_runs1.log 2>&1; wait
  python3 src/nextract/ledgerNE.py --append "stage 1: off identities (prod 4 nfeed binP29SC; Hg Toolik NC_ref config binNXSC)" > /dev/null
  L "NEXTRACT stage 1 done"; echo NE1DONE
elif [ "$1" = 2 ]; then
  cap 0.16 "stage 2"; L "NEXTRACT stage 2 start"
  J=out/NE_jobs2.txt; : > $J
  for c in $NF; do
    python3 $M prod SC $c soil_giveup_diag=1 n_uptake_shared_cap=1 > /dev/null || exit 3; echo "$BP $T/cs_ne/SC/$c $T/out/NE_SC/$c" >> $J
    python3 $M prod SCG2 $c soil_giveup_diag=1 n_uptake_shared_cap=1 soil_giveup_retry=1 > /dev/null || exit 3; echo "$BP $T/cs_ne/SCG2/$c $T/out/NE_SCG2/$c" >> $J
  done
  python3 $M tlk SC soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=1 > /dev/null || exit 3
  python3 $M tlk SCG2 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=1 soil_giveup_retry=1 > /dev/null || exit 3
  python3 $M hg sc '{"soil_giveup_diag": 1, "n_uptake_shared_cap": 1}' > /dev/null || exit 3
  python3 $M hg scg2 '{"soil_giveup_diag": 1, "n_uptake_shared_cap": 1, "soil_giveup_retry": 1, "soil_negpool_fix": 1}' > /dev/null || exit 3
  ( hgarm sc ) & ( hgarm scg2 ) &
  xargs -P 2 -L 1 python3 $H/run_case.py < $J > out/NE_runs2.log 2>&1; wait
  ( rs $BP sites2/NE_T_SC "-p 0 -e 0 -s 200 -t 0 -n 0" ) & ( rs $BP sites2/NE_T_SCG2 "-p 0 -e 0 -s 200 -t 0 -n 0" ) & wait
  python3 src/nextract/ledgerNE.py --append "stage 2: on arms (prod 4 nfeed x SC/SCG2; Toolik-prod SC/SCG2; Hg Toolik sc/scg2)" > /dev/null
  L "NEXTRACT stage 2 done"; echo NE2DONE
fi
