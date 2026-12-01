#!/bin/bash
# §79 item 2 ALDGAP: sp40 from the F1 restart-eq (copy), binR78, lean spec (ALD, LAYERDZ, LAYERTYPE, MOSSDZ, TLAYER monthly), 1 core/run, 2 parallel. HARD cap 0.05 core-h (guard before each pair).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR78; LG="python3 src/init/ledgerR79.py ALD"; KEEP=ALD,LAYERDZ,LAYERTYPE,MOSSDZ,TLAYER
S7=thermal_solver,moss_water_scheme,moss_tc_scheme,org_tc_scheme,snowmelt_heat_cap,richards_ksat_harmonic,richards_lowsat_deriv_fix
declare -A UN=( [AL]=$S7 [AT]=thermal_solver,snowmelt_heat_cap [AW]=moss_water_scheme [AC]=moss_tc_scheme [AO]=org_tc_scheme [AS]=snowmelt_heat_cap [AK]=richards_ksat_harmonic [AD]=richards_lowsat_deriv_fix [AB]="" )
run() { local nm=$1 d=$T/sites2/N2_T_R79_$1 tf=$T/out/N2_T_R79_A_$1.time t0=$(date +%s)
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  python3 src/init/prepR79.py $nm --template MNPP_U0 --keep $KEEP --restart --unset "${UN[$nm]}" || return 3
  ( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 70 $BN -f config.js -l fatal -p 0 -e 0 -s 40 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
guard() { python3 -c "import sys; sys.exit(0 if 0.05 - $($LG) >= $1 else 1)"; }
for pair in "AL AT" "AW AC" "AO AS" "AK AD" "AB"; do
  guard 0.016 || { echo "SKIP $pair: cap guard (used $($LG))"; continue; }
  for nm in $pair; do run $nm & done; wait; echo "ALD used $($LG)"
done
python3 src/init/ledgerR79.py ALD --append "ALDGAP: 8 sp40 runs (all-legacy + 7 single switch-backs) + as-written baseline if cap allowed, binR78, F1 restart-eq copy" > /dev/null; echo ALDDONE
