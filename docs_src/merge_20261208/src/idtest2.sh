#!/bin/bash
# Round 2 (gated binary binHMg): A prod 8 (Hg off, fire off) vs binR R0P_B; B T3K TVC/HPC vs FCA0 (binFC);
# C fire smoke F1c/F1p/E1 (fire 1 -> WIEMIP fixes on) vs binHM (ungated). 13 runs, <=4 parallel.
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
M=/home/ejafarov/tem-dev/hgmerge; T=/home/ejafarov/tem-dev/hg_t2; B=$M/bins/binHMg
H=$M/wt/tests/regression; CS=/home/ejafarov/tem-dev/regress/cs/prod; C=/home/ejafarov/tem-dev/wet-work/rbsmoke/cs
cd $M; mkdir -p out2/PROD cmp2/PROD/A fout2
CASES=$(python3 -c "import json,sys;print(' '.join(json.load(open(sys.argv[1]))['cases']))" $CS/caseset.json)
t0=$(date +%s)
{ for c in $CASES; do echo "$B $CS/$c $M/out2/PROD/$c"; done
  for c in TVC HPC; do echo "$B $T/cs2/FCA0/${c}_Warming_nfeed $M/out2/T3K_${c}_Warming_nfeed"; done
  for c in F1c F1p E1; do echo "$B $C/$c $M/fout2/${c}_binHMg"; done; } > jobs2.txt
xargs -P 4 -L 1 python3 $H/run_case.py < jobs2.txt > runs2.log 2>&1 || true
echo "WALL=$(( $(date +%s) - t0 )) s, 13 cases x (20 spin + 75 main) yr" > idtest2_wall.txt
ln -sfn $M/out2/PROD cmp2/PROD/B; for c in $CASES; do ln -sfn $T/out/R0P_B/$c cmp2/PROD/A/$c; done
echo "A=$T/bins/binR [runs reused from $T/out/R0P_B]" > cmp2/PROD/binaries.txt; echo "B=$B ($(md5sum < $B | cut -c1-32))" >> cmp2/PROD/binaries.txt
python3 $H/summarize.py cmp2/PROD --expect-identical 1 --repeat 0 --strict 0 $CASES > cmp2/PROD.out 2>&1; echo "rc=$?" >> cmp2/PROD.out
OUTDIR=out2 python3 $M/cmp_t3k.py > cmp2/T3K.out 2>&1
for c in F1c F1p E1; do python3 $H/ident.py fout/${c}_binHM fout2/${c}_binHMg > fout2/ident_${c}.json 2>&1; done
echo IDDONE2
