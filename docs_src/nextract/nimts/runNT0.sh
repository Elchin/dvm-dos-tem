#!/bin/bash
# section 71: first identity test of the clean binary bins/binP71 (built from nextract/p71 = prod_wt copy + diag + nimmob_thawshare patches): NT_I0 (nimmob_thawshare 0 explicit) pr100+eq45, compared with GRID_B6 (binP29CNN). Cost counted under NIMTS (cap 0.15).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP71; n=NT_I0
[ -e out/N2_T_$n.time ] && { echo "time file exists"; exit 4; }
t0=$(date +%s); ( cd sites2/N2_T_$n && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 60 $BN -f config.js -l fatal -p 100 -e 45 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > out/N2_T_$n.time
tail -n1 sites2/N2_T_$n/run.log; cat out/N2_T_$n.time
python3 /home/ejafarov/tem-dev/hg_t2/src/diag/cmp71.py $n GRID_B6 45
