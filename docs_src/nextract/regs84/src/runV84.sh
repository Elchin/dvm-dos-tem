#!/bin/bash
# §84 item 1 V4CTL: bin_v4 (read-only, ~/cal-cmt06/bin_v4/dvmdostem_v4_43c28e8f) sp200 from a COPY of X3's end-of-eq restart. HARD cap 0.015 core-h = 54 s summed walls (prep + run + analysis). Run timeout 52 s (union sp200 took 47.3 s).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=/home/ejafarov/cal-cmt06/bin_v4/dvmdostem_v4_43c28e8f; LG="python3 src/init/ledgerR84.py V4CTL"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R84_V_$1.time; }
t0=$(date +%s.%N); python3 src/init/prepX84.py || exit 3; bk prep $t0
d=$T/sites2/N2_T_R84_V_SP; t=$(date +%s.%N)
( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 52 $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk run $t
echo "V4 $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R84_V_run.time) used $($LG)"; echo RUNDONE_V84
