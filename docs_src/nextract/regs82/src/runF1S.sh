#!/bin/bash
# §82 item 3 F1SPIN: eq +310 yr from a COPY of the §81 extended F1 A restart (N2_T_R81_S_FA restart-eq.nc), binR81, TEM_EQ_FROM_RESTART=1 (Elchin: keep the default-off switch). HARD cap 0.02 core-h = 72 s summed walls. Run timeout 70 s minus prep.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR82.py F1S"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R82_F_$1.time; }
t0=$(date +%s.%N); python3 src/init/prepT82.py FA --src N2_T_R81_S_FA --restart eq --prefix F --spec same --nc eq || exit 3; bk prep $t0
d=$T/sites2/N2_T_R82_F_FA; TO=$(python3 -c "print(int(71.0 - 1.5 - $($LG)*3600))"); echo "timeout $TO"
t=$(date +%s.%N); ( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $TO $BN -f config.js -l fatal -p 0 -e 310 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk run $t
echo "FA $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R82_F_run.time) used $($LG)"; echo RUNDONE_F
