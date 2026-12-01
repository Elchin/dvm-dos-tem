#!/bin/bash
# §81 item 1: union build (binR80b, bageq_diag absent = bit-identical to binR78) on a copy of X3's end-of-sp restart, tr 70 yr (1901-1970; X3 'win' = 1940-1970), timeout 60 s, cap 0.01 core-h.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; d=$T/sites2/N2_T_R81_X3; tf=$T/out/N2_T_R81_X_run.time
[ -e $tf ] && { echo "time file exists"; exit 4; }
python3 src/init/ledgerR81.py X3 > /dev/null
t0=$(date +%s.%N); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 60 $T/bins/binR80b -f config.js -l fatal -p 0 -e 0 -s 0 -t 70 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > $tf; echo "$(tail -n1 $d/run.log) $(cat $tf) used $(python3 src/init/ledgerR81.py X3)"; ls $d/output | head -30
