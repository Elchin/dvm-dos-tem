#!/bin/bash
# Identity tests for merge/hg-upstream-fire-20261208 (fire off, default switches). <=4 processes, main n=75.
# A: Hg off, 8-case prod vs binR runs in hg_t2/out/R0P_B (read-only via symlinks).
# B: Hg T3K (FCA0 case dirs, read-only) TVC/HPC vs hg_t2/out/FCA0_* (binFC; = T3K bitwise).
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
M=/home/ejafarov/tem-dev/hgmerge; T=/home/ejafarov/tem-dev/hg_t2; B=$M/bins/binHM
H=$M/wt/tests/regression; CS=/home/ejafarov/tem-dev/regress/cs/prod
cd $M; mkdir -p out cmp/PROD/A
CASES=$(python3 -c "import json,sys;print(' '.join(json.load(open(sys.argv[1]))['cases']))" $CS/caseset.json)
t0=$(date +%s)
for c in $CASES; do echo "$B $CS/$c $M/out/PROD/$c"; done > jobs_prod.txt
for c in TVC HPC; do echo "$B $T/cs2/FCA0/${c}_Warming_nfeed $M/out/T3K_${c}_Warming_nfeed"; done > jobs_t3k.txt
mkdir -p out/PROD
cat jobs_prod.txt jobs_t3k.txt | xargs -P 4 -L 1 python3 $H/run_case.py > runs.log 2>&1 || true
echo "WALL=$(( $(date +%s) - t0 )) s, 10 cases x (20 spin + 75 main) yr" > idtest_wall.txt
ln -sfn $M/out/PROD cmp/PROD/B; for c in $CASES; do ln -sfn $T/out/R0P_B/$c cmp/PROD/A/$c; done
echo "A=$T/bins/binR [runs reused from $T/out/R0P_B]" > cmp/PROD/binaries.txt; echo "B=$B ($(md5sum < $B | cut -c1-32))" >> cmp/PROD/binaries.txt
python3 $H/summarize.py cmp/PROD --expect-identical 1 --repeat 0 --strict 0 $CASES > cmp/PROD.out 2>&1; echo "rc=$?" >> cmp/PROD.out
python3 $M/cmp_t3k.py > cmp/T3K.out 2>&1
echo IDDONE
