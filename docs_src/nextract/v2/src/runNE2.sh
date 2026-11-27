#!/bin/bash
# NEXTRACT2 test plan runs, <= 4 processes, hard cap 0.25 core-h (src/nextract2/ledgerNE2.py).
# usage: runNE2.sh STAGE  (1 = off identities, 2 = on arms)
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29SC2; BH=$T/bins/binNXSC2; H=$T/wt/tests/regression; M=src/nextract2/mk_ne2.py
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedN2=$(python3 src/nextract2/ledgerNE2.py)" >> PROGRESS.md; }
cap() { u=$(python3 src/nextract2/ledgerNE2.py); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.25 else 1)" || { echo "STOP cap: used $u + $1 > 0.25"; L "NEXTRACT2 STOP cap before $2"; exit 9; }; }
rs() { local B=$1 d=$2 a=$3 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 300 $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
hgarm() { rs $BH sites2/N2_$1_S "-p 0 -e 0 -s 200 -t 0 -n 0" || return
  [ -f sites2/N2_$1_S/output/restart-sp.nc ] || { echo "no restart-sp $1"; return; }
  [ -e sites2/N2_$1_C/restart_in/restart-sp.nc ] && { echo "restart exists $1"; return; }
  cp sites2/N2_$1_S/output/restart-sp.nc sites2/N2_$1_C/restart_in/restart-sp.nc   # new copy
  rs $BH sites2/N2_$1_C "-p 0 -e 0 -s 0 -t 75 -n 0"; }
export -f rs hgarm; export T BH
NF="HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed"
if [ "$1" = 1 ]; then
  cap 0.075 "stage 1"; L "NEXTRACT2 stage 1 start (binP29SC2 $(md5sum < $BP | cut -c1-8), binNXSC2 $(md5sum < $BH | cut -c1-8))"
  J=out/N2_jobs1.txt; : > $J
  for c in $NF; do python3 $M prod OFF2 $c > /dev/null || exit 3; echo "$BP $T/cs_ne2/OFF2/$c $T/out/N2_OFF2/$c" >> $J; done
  python3 $M hg off2 '{"soil_giveup_diag": 1}' > /dev/null || exit 3
  ( hgarm off2 ) & 
  xargs -P 3 -L 1 python3 $H/run_case.py < $J > out/N2_runs1.log 2>&1; wait
  python3 src/nextract2/ledgerNE2.py --append "stage 1: off identities (prod 4 nfeed binP29SC2; Hg Toolik NC_ref config binNXSC2)" > /dev/null
  L "NEXTRACT2 stage 1 done"; echo N21DONE
elif [ "$1" = 2 ]; then
  cap 0.16 "stage 2"; L "NEXTRACT2 stage 2 start"
  J=out/N2_jobs2.txt; : > $J
  for c in $NF; do
    python3 $M prod V2 $c soil_giveup_diag=1 n_uptake_shared_cap=2 > /dev/null || exit 3; echo "$BP $T/cs_ne2/V2/$c $T/out/N2_V2/$c" >> $J
    python3 $M prod V2G2 $c soil_giveup_diag=1 n_uptake_shared_cap=2 soil_giveup_retry=1 > /dev/null || exit 3; echo "$BP $T/cs_ne2/V2G2/$c $T/out/N2_V2G2/$c" >> $J
  done
  python3 $M tlk V2 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 > /dev/null || exit 3
  python3 $M tlk V2G2 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 soil_giveup_retry=1 > /dev/null || exit 3
  python3 $M hg v2 '{"soil_giveup_diag": 1, "n_uptake_shared_cap": 2}' > /dev/null || exit 3
  python3 $M hg v2g2 '{"soil_giveup_diag": 1, "n_uptake_shared_cap": 2, "soil_giveup_retry": 1, "soil_negpool_fix": 1}' > /dev/null || exit 3
  ( hgarm v2 ) & ( hgarm v2g2 ) &
  xargs -P 2 -L 1 python3 $H/run_case.py < $J > out/N2_runs2.log 2>&1; wait
  ( rs $BP sites2/N2_T_V2 "-p 0 -e 0 -s 200 -t 0 -n 0" ) & ( rs $BP sites2/N2_T_V2G2 "-p 0 -e 0 -s 200 -t 0 -n 0" ) & wait
  python3 src/nextract2/ledgerNE2.py --append "stage 2: on arms (prod 4 nfeed x V2/V2G2; Toolik-prod V2/V2G2; Hg Toolik v2/v2g2)" > /dev/null
  L "NEXTRACT2 stage 2 done"; echo N22DONE
fi
