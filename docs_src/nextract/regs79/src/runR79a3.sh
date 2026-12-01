#!/bin/bash
# §79 item 2 ALDGAP part 3 (AL6 AL6D AT2C AT2K): sp40 from the F1 restart-eq (copy), binR78, lean spec (ALD, LAYERDZ, LAYERTYPE, MOSSDZ, TLAYER monthly), 1 core/run, 2 parallel. HARD cap 0.05 core-h (guard before each pair).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR78; LG="python3 src/init/ledgerR79.py ALD"; KEEP=ALD,LAYERDZ,LAYERTYPE,MOSSDZ,TLAYER
S7=thermal_solver,moss_water_scheme,moss_tc_scheme,org_tc_scheme,snowmelt_heat_cap,richards_ksat_harmonic,richards_lowsat_deriv_fix
declare -A UN=( [AL6]=thermal_solver,moss_water_scheme,moss_tc_scheme,snowmelt_heat_cap,richards_ksat_harmonic,richards_lowsat_deriv_fix [AL6D]=thermal_solver,moss_water_scheme,moss_tc_scheme,snowmelt_heat_cap,richards_ksat_harmonic,richards_lowsat_deriv_fix,deep_carbon [AT2C]=thermal_solver,snowmelt_heat_cap,moss_water_scheme,moss_tc_scheme [AT2K]=thermal_solver,snowmelt_heat_cap,moss_water_scheme,richards_ksat_harmonic,richards_lowsat_deriv_fix )
run() { local nm=$1 d=$T/sites2/N2_T_R79_$1 tf=$T/out/N2_T_R79_A_$1.time t0=$(date +%s)
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  python3 src/init/prepR79.py $nm --template MNPP_U0 --keep $KEEP --restart --unset "${UN[$nm]}" || return 3
  ( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 70 $BN -f config.js -l fatal -p 0 -e 0 -s 40 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
guard() { python3 -c "import sys; sys.exit(0 if 0.05 - $($LG) >= $1 else 1)"; }
for pair in "AL6 AL6D" "AT2C AT2K"; do
  guard 0.016 || { echo "SKIP $pair: cap guard (used $($LG))"; continue; }
  for nm in $pair; do run $nm & done; wait; echo "ALD used $($LG)"
done
python3 src/init/ledgerR79.py ALD --append "ALDGAP part 3: record-equivalent legacy set (org_tc_scheme is implemented by the record binaries): AL6 six keys, AL6D plus deep_carbon, AT2C, AT2K" > /dev/null; echo ALDDONE
