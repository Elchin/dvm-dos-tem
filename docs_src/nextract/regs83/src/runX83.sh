#!/bin/bash
# §83 item 2 X3SP: sp200 from a COPY of X3's end-of-eq restart, binR81 (no env switch), HARD cap 0.015 core-h = 54 s summed walls (prep + run + analysis). Run timeout 52 s (expected 47.3 s at the measured 0.237 s/yr).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR83.py X3SP"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R83_X_$1.time; }
t0=$(date +%s.%N); python3 src/init/prepX83.py || exit 3; bk prep $t0
d=$T/sites2/N2_T_R83_X_SP; t=$(date +%s.%N)
( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 52 $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk run $t
echo "SP $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R83_X_run.time) used $($LG)"; echo RUNDONE_X83
