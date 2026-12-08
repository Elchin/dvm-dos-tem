#!/bin/bash
# Fire smoke: classic FRI (F1c), process Reburn/Fireweed FRI (F1p), explicit classic (E1); binFC (pre-merge Hg tip) vs binHM (merge).
# Cases read-only from wet-work/rbsmoke/cs; 6 runs, <=4 parallel, 20-yr spin + 75-yr main each.
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
M=/home/ejafarov/tem-dev/hgmerge; C=/home/ejafarov/tem-dev/wet-work/rbsmoke/cs; H=$M/wt/tests/regression
cd $M; mkdir -p fout; t0=$(date +%s)
for c in F1c F1p E1; do for b in binFC:/home/ejafarov/tem-dev/hg_t2/bins/binFC binHM:$M/bins/binHM; do
  echo "${b#*:} $C/$c $M/fout/${c}_${b%%:*}"; done; done > jobs_fire.txt
xargs -P 4 -L 1 python3 $H/run_case.py < jobs_fire.txt > fruns.log 2>&1 || true
echo "WALL=$(( $(date +%s) - t0 )) s, 6 cases" > firetest_wall.txt
for c in F1c F1p E1; do python3 $H/ident.py fout/${c}_binFC fout/${c}_binHM > fout/ident_${c}.json 2>&1; done
echo FIREDONE
