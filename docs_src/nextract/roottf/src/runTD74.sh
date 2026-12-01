#!/bin/bash
# ROOTTF thermal-drift check (section 74): sp200 re-runs (binROOTTF) of F1 (RBLD_S1), INITA (INITA_P1S), ROOTTF A05 and M05 from COPIES of the same restart-eq the original sp runs used, with ALD, TLAYER (y, m), TCLAYER, SNOWTHICK, WATERTAB, LAYERDZ, LAYERDEPTH added to the output spec. Fresh sites N2_T_RTF_TD_<name> (copy of the sp site without output).
# Dynamics are unchanged by the extra outputs: restart-sp.nc of each re-run is compared with the original (cmp). 1 core per run, 2 runs at a time; cap 0.30 core-h (all ROOTTF runs) with pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binROOTTF; LG=src/init/ledgerRTF.py; S2=$T/sites2
left() { python3 -c "print(int((0.30 - $(python3 $LG)) * 3600))"; }
mk() { local nm=$1 src=$2 dst=N2_T_RTF_TD_$1
  [ -e $S2/$dst ] && { echo "exists $dst"; return 2; }
  python3 - $src $dst <<'PY'
import shutil, sys, json, subprocess
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; src, dst = S2 / sys.argv[1], S2 / sys.argv[2]
assert src.exists() and not dst.exists()
shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output", "run.log")); (dst / "output").mkdir()
c = dst / "config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) + "/" not in t; c.write_text(t)
base = subprocess.check_output(["git", "-C", str(Path.home() / "tem-dev/base"), "show", "29f26b5d:config/output_spec.csv"]).decode().splitlines()
spec = dst / "spec.csv"; have = {l.split(",")[0] for l in spec.read_text().splitlines()}; add = []
for l in base:
    f = l.split(",")
    if f[0] in ("ALD", "TLAYER", "TCLAYER", "SNOWTHICK", "WATERTAB", "LAYERDZ", "LAYERDEPTH") and f[0] not in have:
        f[3] = "y"; f[4] = "m" if f[0] == "TLAYER" else ""; add.append(",".join(f))
with open(spec, "a") as fh: fh.write("\n".join(add) + "\n")
(dst / "td74_record.json").write_text(json.dumps({"src": str(src), "spec_added": add}) + "\n"); print("made", dst.name, [a.split(",")[0] for a in add])
PY
}
run() { local nm=$1 d=$S2/N2_T_RTF_TD_$1 t0=$(date +%s) tf=$T/out/N2_T_RTF_TD_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 150 $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "pre-check: 4 runs x est 55 s = 220 core-s vs left $(left) s"; [ $(left) -ge 260 ] || { echo SKIP; exit 0; }
declare -A SRC=( [F1]=N2_T_RBLD_S1 [A1]=N2_T_INITA_P1S [A05]=N2_T_RTF_A05S [M05]=N2_T_RTF_M05S )
for nm in F1 A1 A05 M05; do mk $nm ${SRC[$nm]} || exit 3; done
( run F1 ) & ( run A1 ) & wait
( run A05 ) & ( run M05 ) & wait
for nm in F1 A1 A05 M05; do echo "$nm: $(tail -n1 $S2/N2_T_RTF_TD_$nm/run.log) $(cat out/N2_T_RTF_TD_$nm.time) restart-sp vs original: $(cmp $S2/N2_T_RTF_TD_$nm/output/restart-sp.nc $S2/${SRC[$nm]}/output/restart-sp.nc && echo IDENTICAL)"; done
python3 $LG --append "thermal-drift check: sp200 re-runs with ALD/TLAYER/TCLAYER/SNOWTHICK/WATERTAB output of F1, INITA, A05, M05 from copies of the same restart-eq (binROOTTF)" > /dev/null
echo "RTF used $(python3 $LG) / 0.30 $(date +%T)"; echo TDDONE
