#!/bin/bash
# ROOTTF per-layer uptake diagnostic (section 74): DIAGP0 CSV (diag_layer_nstate 1, eq stage only) on a pr100 + eq40 (eq-stage start, not equilibrated) on fresh copies of the eq sites (A1 = INITA a=0, A05, A20), binROOTTF. Fresh sites N2_T_RTF_PQ_<arm> (copies of the sp site without output; config edited).
# 3 runs in parallel (3 cores); cap 0.30 core-h (all ROOTTF runs) with pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binROOTTF; LG=src/init/ledgerRTF.py; S2=$T/sites2
left() { python3 -c "print(int((0.30 - $(python3 $LG)) * 3600))"; }
echo "pre-check: 3 runs x est 25 s = 75 core-s vs left $(left) s"; [ $(left) -ge 120 ] || { echo SKIP; exit 0; }
declare -A SRC=( [A1]=N2_T_INITA_P1 [A05]=N2_T_RTF_A05 [A20]=N2_T_RTF_A20 )
for nm in A1 A05 A20; do
  [ -e $S2/N2_T_RTF_PQ_$nm ] && { echo "exists $nm"; exit 2; }
  python3 - ${SRC[$nm]} N2_T_RTF_PQ_$nm <<'PY' || exit 3
import shutil, sys, json
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; src, dst = S2 / sys.argv[1], S2 / sys.argv[2]
assert src.exists() and not dst.exists()
shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output", "run.log")); (dst / "output").mkdir()
c = dst / "config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) + "/" not in t; d = json.loads(t); d["model_settings"]["diag_layer_nstate"] = 1; c.write_text(json.dumps(d, indent=2) + "\n"); print("made", dst.name)
PY
done
run() { local nm=$1 d=$S2/N2_T_RTF_PQ_$1 t0=$(date +%s) tf=$T/out/N2_T_RTF_PQ_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env CNN_DIAG=1 DIAG_LN_Y0=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 80 $BN -f config.js -l fatal -p 100 -e 40 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; }
( run A1 ) & ( run A05 ) & ( run A20 ) & wait
for nm in A1 A05 A20; do echo "$nm: $(tail -n1 $S2/N2_T_RTF_PQ_$nm/run.log) $(cat out/N2_T_RTF_PQ_$nm.time) csv rows $(wc -l < $S2/N2_T_RTF_PQ_$nm/output/diag_layer_nstate.csv 2>/dev/null)"; done
python3 $LG --append "per-layer uptake diagnostic: pr100+eq40 with diag_layer_nstate 1 on fresh copies of the eq sites of A1 (INITA a=0), A05, A20 (binROOTTF)" > /dev/null
echo "RTF used $(python3 $LG) / 0.30 $(date +%T)"; echo PLDONE
