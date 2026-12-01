#!/bin/bash
# §78 R2a: lineage identity on the regression protocol (run_case.py: 20-yr spin-up + 75-yr main), TVC_Warming_nfeed: union build binR78 (all new keys absent = legacy defaults) on fresh copies of regr71/cs/TVC_OFF (no energy_diag) and TVC_OFFE (energy_diag 1),
# compared with the record-lineage results regr71/B (binP71, OFF) and regr71/BE (binP71, OFF, energy_diag key ignored). 2 runs in parallel, 1 core each. New dirs only.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/init/ledgerR78.py; RC=/home/ejafarov/tem-dev/nextract/wt/tests/regression/run_case.py; BN=$T/bins/binR78
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
mkdir -p regr78/cs; [ -e regr78/cs/TVC_OFF ] && { echo "exists case copy"; exit 2; }
cp -r regr71/cs/TVC_OFF regr78/cs/TVC_OFF; cp -r regr71/cs/TVC_OFFE regr78/cs/TVC_OFFE
one() { local k=$1 c=$2 t0=$(date +%s); [ -e regr78/$k ] && { echo "exists $k"; return; }; [ -e out/N2_T_R78_R_$k.time ] && { echo "time exists $k"; return; }
        timeout 250 python3 $RC $BN regr78/cs/$c regr78/$k > regr78/$k.log 2>&1; echo WALL=$(( $(date +%s) - t0 )) > out/N2_T_R78_R_$k.time; }
( one U_OFF TVC_OFF ) & ( one U_OFFE TVC_OFFE ) & wait
for k in U_OFF U_OFFE; do echo "$k: $(tail -n1 regr78/$k.log | cut -c1-120) $(cat out/N2_T_R78_R_$k.time)"; done
md5sum $BN
echo "== identity union legacy vs binP71 OFF (regr71/B)"; python3 /home/ejafarov/tem-dev/nextract/wt/tests/regression/ident.py regr71/B regr78/U_OFF regr71/B regr78/U_OFF | tail -8
echo "== identity union (energy_diag 1) vs binP71 BE"; python3 /home/ejafarov/tem-dev/nextract/wt/tests/regression/ident.py regr71/BE regr78/U_OFFE regr71/BE regr78/U_OFFE | tail -8
python3 $LG --append "R2a identity: regression protocol TVC_Warming_nfeed (20+75 yr), union build binR78 with the new keys absent, case without and with energy_diag 1, vs binP71 OFF (regr71/B, BE), 2 parallel runs" > /dev/null
echo "REGS1 used $(python3 $LG) / 0.60 $(date +%T)"; echo R2ADONE
