# process-fire fix check: all runs n <= 75, <= 2 model processes at once, fresh dirs only
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
P=~/tem-dev/panarctic_ready; H=$P/wt/tests/regression; R=$P/runs/PF; cd $P
test ! -e $R; mkdir -p $R
FW=$P/bins/binFW; HD=$P/bins/binHD; CS=/home/ejafarov/tem-dev/wet-work/rbsmoke/cs
# 1. debug run, same protocol as runs/FD D1/D4 (copy of the pre-merge binFC spin restart, -n 17, -l debug)
python3 - <<'PY'
import json, shutil
from pathlib import Path
P = Path.home()/"tem-dev/panarctic_ready"; C = Path("/home/ejafarov/tem-dev/wet-work/rbsmoke/cs/F1p"); SP = Path("/home/ejafarov/tem-dev/hgmerge/fout/F1p_binFC/spin000/output/restart-sc.nc")
cm = json.loads((C/"case.json").read_text()); d = P/"runs/PF/DBG_F1p_binFW"; assert not d.exists()
shutil.copytree(C/"main", d, ignore=shutil.ignore_patterns("output")); shutil.copytree(C/"parameters", d/"parameters", dirs_exist_ok=True)
(d/"output").mkdir(); shutil.copy2(SP, d/"output/restart-tr.nc")
c = d/"config/config.js"; t = c.read_text().replace(cm["stage_root"]["main"], str(d)); assert cm["stage_root"]["main"] not in t; c.write_text(t)
PY
( cd $R/DBG_F1p_binFW; env -i PATH=/usr/bin:/bin HOME=/tmp LANG=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LD_LIBRARY_PATH=$REG_LD_LIBRARY_PATH \
  /usr/bin/time -f "PF_DBG_F1p_binFW %e s wall %U user %S sys" -o $P/time/PF_DBG_F1p_binFW.time $FW -p 0 -e 0 -s 0 -t 0 -n 17 -f config/config.js -l debug --no-output-cleanup < /dev/null > dbg.log 2>&1; echo "DBG EXIT=$?" ) > $R/dbg_exit.txt
# 2. fire cases (spin 20 + main 75) and 3. fire-off regression sets with binFW
{ for c in F1p F1c; do for b in FW HD; do echo "$P/bins/bin$b $CS/$c $R/FIRE/${c}_bin$b"; done; done
  for s in prod calib8; do awk -v fw=$FW -v r=$R/REG_$s/A '$1 ~ /binHD$/ && $3 ~ /\/B\// {n=split($3,a,"/"); print fw, $2, r"/"a[n]}' runs/REG_${s}_PR1vHD/jobs.txt; done; } > $R/jobs.txt
mkdir -p $R/FIRE $R/REG_prod/A $R/REG_calib8/A; wc -l $R/jobs.txt
/usr/bin/time -f "PF_runs %e s wall %U user %S sys" -o $P/time/PF_runs.time xargs -P 2 -L 1 python3 $H/run_case.py < $R/jobs.txt > $P/logs/pf_runs.log 2>&1 || true
for s in prod calib8; do
  CASES=$(ls $R/REG_$s/A); ln -sfn $P/runs/REG_${s}_PR1vHD/B $R/REG_$s/B
  python3 $H/summarize.py $R/REG_$s --expect-identical 1 --repeat 0 --strict 0 $CASES > $R/REG_$s.out 2>&1; echo "rc=$?" >> $R/REG_$s.out
done
# 4. unit tests
( J=2 /usr/bin/time -f "unittest_pf %e s wall %U user %S sys" -o $P/time/unittest_pf.time bash ~/tem-dev/build.sh $P/wt unittest > $P/logs/unittest_pf.log 2>&1; echo "rc=$?" >> $P/logs/unittest_pf.log )
echo S2DONE > $R/S2DONE
