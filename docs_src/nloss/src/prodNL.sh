#!/bin/bash
# NLOSS copy of src/fconn/prodFC.sh (binNL1 vs the binR runs of out/R0P_B)
# FCONN (copy of src/t3/prodT3.sh): binFC vs the binR runs of out/R0P_B. was: T3 (copy of src/evd/prodB.sh): binT3 vs the binR runs of out/R0P_B (reused read-only via cmp/ symlinks). was: B (copy of src/reem/prodR.sh): binB vs binR runs of out/R0P_B. was: DOC step 2 Hg-off 8-case prod identity: binS2 (B, new runs) vs the binD1b (= c7e8c77d code) B runs of out/D4R2_prod (reused
# read-only via symlinks in cmp/, outside out/ so the ledger does not count them twice). usage: prodS2.sh LABEL
T=/home/ejafarov/tem-dev/hg_t2; cd $T; L=$1; B=${BINP:-$T/bins/binNL1}; H=$T/wt/tests/regression; CS=/home/ejafarov/tem-dev/regress/cs/prod
[ -e out/${L}_B ] && { echo "exists"; exit 3; }; mkdir -p out/${L}_B cmp/$L/A
CASES=$(python3 -c "import json,sys;print(' '.join(json.load(open(sys.argv[1]))['cases']))" $CS/caseset.json)
for c in $CASES; do echo "$B $CS/$c $T/out/${L}_B/$c"; done > out/${L}_B/jobs.txt
xargs -P 4 -L 1 python3 $H/run_case.py < out/${L}_B/jobs.txt > out/${L}_B/runs.log 2>&1 || true
ln -s $T/out/${L}_B cmp/$L/B; for c in $CASES; do ln -s $T/out/R0P_B/$c cmp/$L/A/$c; done
echo "A=$T/bins/binR ($(md5sum < bins/binR | cut -c1-32)) [runs reused from out/R0P_B]" > cmp/$L/binaries.txt
echo "B=$B ($(md5sum < $B | cut -c1-32))" >> cmp/$L/binaries.txt
python3 $H/summarize.py cmp/$L --expect-identical 1 --repeat 0 --strict 0 $CASES > cmp/$L.out 2>&1; echo "rc=$?" >> cmp/$L.out
echo "- $(date -u '+%F %H:%M UTC') prod identity $L: $(grep RESULT cmp/$L.out | tail -1) usedNL=$(python3 src/nloss/ledgerNL.py)" >> PROGRESS.md
