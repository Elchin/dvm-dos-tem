#!/bin/bash
# §86 item 3: scored n_rescale_mode 1 F1 eq rebuild, ONE run -p 100 -e 1000 from scratch with binR85 (cap 0.08 core-h = 288 s summed walls over prep, run, analysis; a full 1810 yr does not fit: 0.215 s/yr x 1910 = 410 s).
# bageq_diag restricted to stage years 900-999 (BAGEQ_Y0/Y1). Run timeout: argument 1 (s). Booked N2_T_R86_M_*.time.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR85; LG="python3 src/init/ledgerR86.py RB"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R86_M_$1.time; }
[ -e $T/out/N2_T_R86_M_runA.time ] && { echo "time exists"; exit 4; }
t0=$(date +%s.%N); python3 src/init/prepM86.py || exit 3; bk prepA $t0
d=$T/sites2/N2_T_R86_M_A; t=$(date +%s.%N)
( cd $d && env BAGEQ_Y0=900 BAGEQ_Y1=999 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout ${1:-270} $BN -f config.js -l fatal -p 100 -e 1000 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runA $t
echo "M $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R86_M_runA.time) used $($LG)"; echo RUNDONE_M86
