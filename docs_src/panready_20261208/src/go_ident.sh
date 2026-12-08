# Item 4 switch-off identity: 8 fire-off Hg-off prod cases, binPR0 (85ebb030, pre-port) vs binPR1 (port, switches absent = 0). <=4 parallel.
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
P=~/tem-dev/panarctic_ready; H=$P/wt/tests/regression; CS=/home/ejafarov/tem-dev/regress/cs/prod; cd $P
CASES=$(python3 -c "import json,sys;print(' '.join(json.load(open(sys.argv[1]))['cases']))" $CS/caseset.json)
mkdir -p runs/ID; for b in PR0 PR1; do for c in $CASES; do echo "$P/bins/bin$b $CS/$c $P/runs/ID/$b/$c"; done; done > jobs_ident.txt
t0=$(date +%s)
/usr/bin/time -f "ident_16runs %e s wall %U user %S sys" -o time/ident_16runs.time xargs -P 4 -L 1 python3 $H/run_case.py < jobs_ident.txt > logs/ident_runs.log 2>&1 || true
mkdir -p cmp/PR0vPR1/A; ln -sfn $P/runs/ID/PR1 cmp/PR0vPR1/B; for c in $CASES; do ln -sfn $P/runs/ID/PR0/$c cmp/PR0vPR1/A/$c; done
python3 $H/summarize.py cmp/PR0vPR1 --expect-identical 1 --repeat 0 --strict 0 $CASES > cmp/PR0vPR1.out 2>&1; echo "rc=$?" >> cmp/PR0vPR1.out
mkdir -p cmp/HMgvPR0/A; ln -sfn $P/runs/ID/PR0 cmp/HMgvPR0/B; for c in $CASES; do ln -sfn /home/ejafarov/tem-dev/hgmerge/out2/PROD/$c cmp/HMgvPR0/A/$c; done
python3 $H/summarize.py cmp/HMgvPR0 --expect-identical 1 --repeat 0 --strict 0 $CASES > cmp/HMgvPR0.out 2>&1; echo "rc=$?" >> cmp/HMgvPR0.out
tail -4 cmp/PR0vPR1.out cmp/HMgvPR0.out; echo IDENTDONE
