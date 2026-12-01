#!/bin/bash
# GRID stage 1 (builds), arm list as arguments (<= 4 parallel): runGRIDB.sh K1 K2 ...; cap pre-check: limit = (left - 50 s per arm reserved for its sp200) / N, refuse if < 130 s, max 300 s.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; LG=src/grid/ledgerGRID.py; CAP=0.55; ARMS="$@"; N=$#; [ $N -le 4 ] || { echo "max 4"; exit 2; }
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 100 -e 1000 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for k in $ARMS; do s=N2_T_GRID_B$k; [ -e sites2/$s/output ] && ls sites2/$s/output | grep -q restart && { echo "output exists $s"; exit 2; }; done
l=$(( ($(left) - 50 * N) / N )); echo "arms $ARMS left $(left)s limit $l s each $(date +%T)"; [ $l -ge 130 ] || { echo "SKIP: limit $l < 130 s (cap)"; exit 0; }; [ $l -gt 300 ] && l=300
for k in $ARMS; do ( rs sites2/N2_T_GRID_B$k $l ) & done; wait
for k in $ARMS; do echo "B$k: $(tail -n1 sites2/N2_T_GRID_B$k/run.log | cut -c1-120) $(cat out/N2_T_GRID_B$k.time)"; done
python3 $LG --append "stage 1b: builds pr100+eq1000 B$(echo $ARMS | tr ' ' ',B') (moss OFF), bnf_asym 0.15 fnloss 0.0041, restart_from empty (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo GRIDB_DONE_$(echo $ARMS | tr ' ' _)
