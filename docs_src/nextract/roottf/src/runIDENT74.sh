#!/bin/bash
# section 74 ROOTTF identity: regression protocol (run_case.py: 20-yr spin-up + 75-yr main) on TVC_Warming_nfeed (H4 case copy), binROOTTF with the option absent (C0) and roottf_access 0.0 explicit (C1), 2 runs in parallel;
# compared with regr71/B (binP71, OFF) by ident.py. Case copy for C1 is a new dir (cp -r), originals untouched.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/init/ledgerRTF.py; RC=/home/ejafarov/tem-dev/rts/tests/regression/run_case.py; BN=$T/bins/binROOTTF
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
left=$(python3 -c "print(int((0.30-$(python3 $LG))*3600))"); echo "pre-check: 2 runs x est 50 s = 100 core-s vs left $left s"; [ $left -ge 400 ] || { echo SKIP; exit 0; }
mkdir -p regr74/cs; [ -e regr74/cs/TVC_A0 ] && { echo "exists case copy"; exit 2; }
cp -r regr71/cs/TVC_OFF regr74/cs/TVC_OFF_copy; cp -r regr71/cs/TVC_OFF regr74/cs/TVC_A0
python3 - <<'PY'
import json
p="regr74/cs/TVC_A0/case.json"; d=json.load(open(p)); assert "roottf_access" not in d["model_settings"]; d["model_settings"]["roottf_access"]=0.0; json.dump(d,open(p,"w"),indent=1)
PY
one() { local k=$1 c=$2 t0=$(date +%s); [ -e regr74/$k ] && { echo "exists $k"; return; }; timeout 150 python3 $RC $BN regr74/cs/$c regr74/$k > regr74/$k.log 2>&1; echo WALL=$(( $(date +%s) - t0 )) > out/N2_T_RTF_R_$k.time; }
( one C0 TVC_OFF_copy ) & ( one C1 TVC_A0 ) & wait
for k in C0 C1; do echo "$k: $(tail -n1 regr74/$k.log) $(cat out/N2_T_RTF_R_$k.time)"; done
md5sum $BN
python3 /home/ejafarov/tem-dev/nextract/wt/tests/regression/ident.py regr71/B regr74/C0 regr71/B regr74/C1 | tail -6
python3 $LG --append "identity: regression protocol TVC_Warming_nfeed (run_case.py 20+75 yr), binROOTTF option absent (C0) and roottf_access 0.0 (C1) vs binP71 OFF (regr71/B), 2 parallel runs" > /dev/null
echo "RTF used $(python3 $LG) / 0.30 $(date +%T)"; echo IDENTDONE
