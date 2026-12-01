#!/bin/bash
# section 71, runs 4: energy_diag 1 on the regression cases: BE = binP71 OFF, CE = binP71 nimmob_thawshare 1 (closure.py then reports the thermal-step energy residual)
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/diag/ledgerX.py; RC=/home/ejafarov/tem-dev/rts/tests/regression/run_case.py; export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
n1=$(python3 -c "print(int((0.15-$(python3 $LG NT 0.15 NIMTS))*3600))"); echo "pre-check: 2 runs x est 40 s vs NIMTS left $n1 s"; [ $n1 -ge 120 ] || { echo SKIP; exit 0; }
one() { local k=$1 b=$2 c=$3 t0=$(date +%s); [ -e regr71/$k ] && return; timeout 120 python3 $RC $b regr71/cs/$c regr71/$k > regr71/$k.log 2>&1; echo WALL=$(( $(date +%s) - t0 )) > out/N2_T_NT_R_$k.time; }
( one BE $T/bins/binP71 TVC_OFFE ) & ( one CE $T/bins/binP71 TVC_ONE ) & wait
for k in BE CE; do echo "$k: $(tail -n1 regr71/$k.log) $(cat out/N2_T_NT_R_$k.time)"; done
python3 $LG NT 0.15 NIMTS --append "runs 4: energy_diag 1 regression cases BE (OFF) CE (mode 1)" >/dev/null; echo "NIMTS used $(python3 $LG NT 0.15 NIMTS) / 0.15"; echo RUN4DONE
