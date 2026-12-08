# Item 4 (process fire) diagnosis: F1p main, -n 17 (first FRI fire at main yr 15), debug log; all from COPIES of the pre-merge
# binFC spin restart, so the start state is identical. D1 binFC (pre-merge), D2 binPR0 default (fire_wiemip_fixes -1 -> 1), D3 binPR0 fixes 0.
P=~/tem-dev/panarctic_ready; C=/home/ejafarov/tem-dev/wet-work/rbsmoke/cs/F1p; SP=/home/ejafarov/tem-dev/hgmerge/fout/F1p_binFC/spin000/output/restart-sc.nc
cd $P; mkdir -p runs/FD
python3 - <<'PY'
import json, shutil, sys
from pathlib import Path
P = Path.home()/"tem-dev/panarctic_ready"; C = Path("/home/ejafarov/tem-dev/wet-work/rbsmoke/cs/F1p"); SP = Path("/home/ejafarov/tem-dev/hgmerge/fout/F1p_binFC/spin000/output/restart-sc.nc")
cm = json.loads((C/"case.json").read_text())
for name, fx in (("D1_binFC", None), ("D2_PR0_fix_default", None), ("D3_PR0_fix0", 0)):
    d = P/"runs/FD"/name; assert not d.exists()
    shutil.copytree(C/"main", d, ignore=shutil.ignore_patterns("output")); shutil.copytree(C/"parameters", d/"parameters", dirs_exist_ok=True)
    (d/"output").mkdir(); shutil.copy2(SP, d/"output/restart-tr.nc")
    c = d/"config/config.js"; t = c.read_text().replace(cm["stage_root"]["main"], str(d)); assert cm["stage_root"]["main"] not in t
    if fx is not None:
        assert '"fire_wiemip_fixes"' not in t; t = t.replace('"model_settings": {', '"model_settings": {\n    "fire_wiemip_fixes": %d,' % fx, 1); assert '"fire_wiemip_fixes"' in t
    c.write_text(t); print(name, "staged")
PY
run() { N=$1; B=$2; cd $P/runs/FD/$N; env -i PATH=/usr/bin:/bin HOME=/tmp LANG=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib \
  /usr/bin/time -f "FD_$N %e s wall %U user %S sys" -o $P/time/FD_$N.time $B -p 0 -e 0 -s 0 -t 0 -n 17 -f config/config.js -l debug --no-output-cleanup < /dev/null > dbg.log 2>&1; echo "$N EXIT=$?"; }
run D1_binFC /home/ejafarov/tem-dev/hg_t2/bins/binFC & run D2_PR0_fix_default $P/bins/binPR0 & run D3_PR0_fix0 $P/bins/binPR0 & wait
for d in runs/FD/*/; do echo "== $d $(grep -c 'Surface fire ignited' $d/dbg.log) ignited, $(grep -c 'cannot dry fuel' $d/dbg.log) cannot-dry, $(grep -c 'HELP!! - WILD FIRE' $d/dbg.log) fire calls"; done
echo FDDONE
