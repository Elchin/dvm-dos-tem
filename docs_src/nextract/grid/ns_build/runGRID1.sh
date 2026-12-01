#!/bin/bash
# GRID stage 1 (section 65): eight builds pr100 + eq1000 (binP29CNN, CNN_DIAG=1), at most 4 in parallel (2 waves of 4), cap pre-check per wave. restart_from empty, nothing reused.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; LG=src/grid/ledgerGRID.py; CAP=0.55; RES=400   # RES = reserve (s) for stage 2 (8 x ~50 s)
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 100 -e 1000 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for k in 1 2 3 4 5 6 7 8; do s=N2_T_GRID_B$k; [ -e sites2/$s/output ] && ls sites2/$s/output | grep -q restart && { echo "output exists $s"; exit 2; }; done
md5sum $BN; echo "start left $(left)s $(date +%T)"
# wave 1: moss ON arms (B8 B7 B6 B5); limit leaves room for wave 2 at 4 x 150 s plus the stage-2 reserve
l1=$(( ($(left) - RES - 600) / 4 )); echo "wave 1 limit $l1 s each"; [ $l1 -ge 200 ] || { echo "SKIP wave 1: limit $l1 < 200 s (cap)"; exit 0; }
[ $l1 -gt 300 ] && l1=300
for k in 8 7 6 5; do ( rs sites2/N2_T_GRID_B$k $l1 ) & done; wait
for k in 8 7 6 5; do echo "B$k: $(tail -n1 sites2/N2_T_GRID_B$k/run.log | cut -c1-120) $(cat out/N2_T_GRID_B$k.time)"; done
python3 $LG --append "stage 1a: builds pr100+eq1000 B5-B8 (moss ON, NORG scale 1.0/0.6/0.35/0.20), bnf_asym 0.15 fnloss 0.0041, restart_from empty (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"
# wave 2: moss OFF arms (B4 B3 B2 B1), pre-check
l2=$(( ($(left) - RES) / 4 )); echo "wave 2 limit $l2 s each"; [ $l2 -ge 150 ] || { echo "SKIP wave 2: limit $l2 < 150 s (cap)"; echo GRID1PARTIAL; exit 0; }
[ $l2 -gt 300 ] && l2=300
for k in 4 3 2 1; do ( rs sites2/N2_T_GRID_B$k $l2 ) & done; wait
for k in 4 3 2 1; do echo "B$k: $(tail -n1 sites2/N2_T_GRID_B$k/run.log | cut -c1-120) $(cat out/N2_T_GRID_B$k.time)"; done
python3 $LG --append "stage 1b: builds pr100+eq1000 B1-B4 (moss OFF, NORG scale 1.0/0.6/0.35/0.20), bnf_asym 0.15 fnloss 0.0041, restart_from empty (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo GRID1DONE
