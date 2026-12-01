#!/bin/bash
# §86 item 1: A = in-process -p 10 -e 12 -s 1 with the dump binary; B = fresh process from a copy of A's restart-eq.nc, -p 0 -e 0 -s 1. Booked N2_T_R86_D_*.time.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR86d
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R86_D_$1.time; }
[ -e $T/out/N2_T_R86_D_runA.time ] && { echo "time exists"; exit 4; }
t0=$(date +%s.%N); python3 src/init/prepD86.py A || exit 3; bk prepA $t0
d=$T/sites2/N2_T_R86_D_A; t=$(date +%s.%N)
( cd $d && env SNOWDUMP=$d/snowdump.txt OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 60 $BN -f config.js -l fatal -p 10 -e 12 -s 1 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runA $t
echo "A $(tail -n1 $d/run.log) $(cat out/N2_T_R86_D_runA.time)"; ls $d/output | head -20
t0=$(date +%s.%N); python3 src/init/prepD86.py B || exit 3; bk prepB $t0
d=$T/sites2/N2_T_R86_D_B; t=$(date +%s.%N)
( cd $d && env SNOWDUMP=$d/snowdump.txt OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 30 $BN -f config.js -l fatal -p 0 -e 0 -s 1 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runB $t
echo "B $(tail -n1 $d/run.log) $(cat out/N2_T_R86_D_runB.time)"; wc -l sites2/N2_T_R86_D_A/snowdump.txt sites2/N2_T_R86_D_B/snowdump.txt
