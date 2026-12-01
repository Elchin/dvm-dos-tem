#!/bin/bash
# section 71, runs 3: regression protocol (rts/tests/regression/run_case.py: 20-yr sc spin-up + 75-yr main) on TVC_Warming_nfeed (H4 case copy), 3 runs in parallel:
#   A = binP29CNN, case OFF;  B = binP71 (new switches absent), case OFF;  C = binP71, case ON (thawfrac_decomp 1 [already in the case] + nimmob_thawshare 1)
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/diag/ledgerX.py; RC=/home/ejafarov/tem-dev/rts/tests/regression/run_case.py
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
n1=$(python3 -c "print(int((0.15-$(python3 $LG NT 0.15 NIMTS))*3600))")
echo "pre-check: 3 runs x est 45 s = 135 core-s vs NIMTS left $n1 s"; [ $n1 -ge 200 ] || { echo "SKIP over cap"; exit 0; }
one() { local k=$1 b=$2 c=$3 t0=$(date +%s); [ -e regr71/$k ] && { echo "exists $k"; return; }; timeout 150 python3 $RC $b regr71/cs/$c regr71/$k > regr71/$k.log 2>&1; echo WALL=$(( $(date +%s) - t0 )) > out/N2_T_NT_R_$k.time; }
( one A $T/bins/binP29CNN TVC_OFF ) & ( one B $T/bins/binP71 TVC_OFF ) & ( one C $T/bins/binP71 TVC_ON ) & wait
for k in A B C; do echo "$k: $(tail -n1 regr71/$k.log) $(cat out/N2_T_NT_R_$k.time)"; done
python3 $LG NT 0.15 NIMTS --append "runs 3: regression protocol TVC_Warming_nfeed (run_case.py: 20-yr spin-up + 75-yr main) A binP29CNN OFF, B binP71 OFF, C binP71 nimmob_thawshare 1" >/dev/null
echo "NIMTS used $(python3 $LG NT 0.15 NIMTS) / 0.15 $(date +%T)"; echo RUN3DONE
