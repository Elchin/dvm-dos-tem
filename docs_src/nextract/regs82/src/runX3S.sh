#!/bin/bash
# §82 item 2 X3EQSP: pr100+eqK from scratch (PE) and sp200 from a copy of X3's end-of-eq restart (SP), binR81 (no env switch), X3 stage-1 config copy. HARD cap 0.02 core-h = 72 s summed walls (prep, runs, analysis). Timeouts: SP 40 s, PE 27 s. Run concurrently (separate cores).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; K=${1:-30}; LG="python3 src/init/ledgerR82.py X3S"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R82_X_$1.time; }
t0=$(date +%s.%N); python3 src/init/prepX3S.py || exit 3; bk prep $t0
run() { local nm=$1 to=$2 args="$3" d=$T/sites2/N2_T_R82_X_$1; [ -e $T/out/N2_T_R82_X_run_$nm.time ] && { echo "time file exists"; return 4; }
  local t=$(date +%s.%N); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $to $BN -f config.js -l fatal $args > run.log 2>&1; echo EXIT=$? >> run.log ); bk run_$nm $t; echo "$nm $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R82_X_run_$nm.time)"; }
run PE 27 "-p 100 -e $K -s 0 -t 0 -n 0" & run SP 40 "-p 0 -e 0 -s 200 -t 0 -n 0" & wait
echo "used $($LG)"; echo RUNDONE_X
