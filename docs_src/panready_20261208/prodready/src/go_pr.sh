P=~/tem-dev/panarctic_ready; W=$P/wt; cd $P; export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
while ! grep -q BUILDUTDONE logs/build_hd.log; do sleep 10; done
grep -q "build rc=0" logs/build_hd.log || { echo "BUILD FAILED" >> logs/go_pr.log; exit 1; }
echo "phase1 regression $(date)" >> logs/go_pr.log
for cs in prod calib8; do
  /usr/bin/time -f "reg_$cs %e s wall %U user %S sys" -o time/reg_${cs}_PR1vHD.time bash $W/tests/regression/run_regression.sh -j 4 bins/binPR1 bins/binHD ~/tem-dev/regress/cs/$cs runs/REG_${cs}_PR1vHD > logs/reg_${cs}.log 2>&1; echo "reg $cs exit=$?" >> logs/go_pr.log
done
echo "phase2 checks $(date)" >> logs/go_pr.log
python3 prod_ready/mk_pr.py > prod_ready/jobs.txt && xargs -P 4 -L 1 bash runjob.sh < prod_ready/jobs.txt > logs/pr_runs.log 2>&1
echo "phase3 scratch fire-fix build $(date)" >> logs/go_pr.log
S=$P/scratch_firefix; mkdir -p $S; rsync -a --exclude .git --exclude '*.o' $W/ $S/src/
F=$S/src/external/Fireweed/C++/FireweedRAFireSpread.cpp; grep -n "\[\](int i) { return i == 0.0; }" $F >> logs/go_pr.log
python3 - "$F" <<'PY'
import sys; f=sys.argv[1]; t=open(f).read(); a="[](int i) { return i == 0.0; }"; assert t.count(a)==1, t.count(a)
open(f,"w").write(t.replace(a,"[](double w) { return w == 0.0; }")); print("patched scratch copy")
PY
(cd $S/src && make clean > /dev/null 2>&1 || true)
J=2 /usr/bin/time -f "build_firefix %e s wall %U user %S sys" -o time/build_firefix.time bash ~/tem-dev/build.sh $S/src > logs/build_firefix.log 2>&1; echo "firefix build rc=$?" >> logs/go_pr.log
cp $S/src/dvmdostem $S/binFF 2>/dev/null
C=/home/ejafarov/tem-dev/wet-work/rbsmoke/cs/F1p; SP=/home/ejafarov/tem-dev/hgmerge/fout/F1p_binFC/spin000/output/restart-sc.nc
python3 - <<'PY'
import json, shutil
from pathlib import Path
P = Path.home()/"tem-dev/panarctic_ready"; C = Path("/home/ejafarov/tem-dev/wet-work/rbsmoke/cs/F1p"); SP = Path("/home/ejafarov/tem-dev/hgmerge/fout/F1p_binFC/spin000/output/restart-sc.nc")
cm = json.loads((C/"case.json").read_text())
for name in ("D4_firefix_scratch", "D5_binHD"):
    d = P/"runs/FD"/name; assert not d.exists()
    shutil.copytree(C/"main", d, ignore=shutil.ignore_patterns("output")); shutil.copytree(C/"parameters", d/"parameters", dirs_exist_ok=True)
    (d/"output").mkdir(); shutil.copy2(SP, d/"output/restart-tr.nc")
    c = d/"config/config.js"; t = c.read_text().replace(cm["stage_root"]["main"], str(d)); c.write_text(t)
PY
run() { N=$1; B=$2; cd $P/runs/FD/$N; env -i PATH=/usr/bin:/bin HOME=/tmp LANG=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib \
  /usr/bin/time -f "FD_$N %e s wall %U user %S sys" -o $P/time/FD_$N.time $B -p 0 -e 0 -s 0 -t 0 -n 17 -f config/config.js -l debug --no-output-cleanup < /dev/null > dbg.log 2>&1; echo "$N EXIT=$?" >> $P/logs/go_pr.log; }
[ -x $S/binFF ] && run D4_firefix_scratch $S/binFF & run D5_binHD $P/bins/binHD & wait
cd $P; for d in runs/FD/D1_binFC runs/FD/D3_PR0_fix0 runs/FD/D4_firefix_scratch runs/FD/D5_binHD; do echo "== $d ignited=$(grep -c 'Surface fire ignited' $d/dbg.log) cannotdry=$(grep -c 'cannot dry fuel' $d/dbg.log) $(grep -m1 'Igniting fire intensity' $d/dbg.log)" >> logs/go_pr.log; done
echo "GOPRDONE $(date)" >> logs/go_pr.log
