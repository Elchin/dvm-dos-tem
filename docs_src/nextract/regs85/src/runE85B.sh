#!/bin/bash
# §85 item 2 EQ segment B: +500 eq years from a COPY of A's restart-eq.nc (TEM_EQ_FROM_RESTART=1, the baseline's extension protocol), same binary. Run timeout: argument 1 (s).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR85.py EQ"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R85_E_$1.time; }
[ -e $T/out/N2_T_R85_E_runB.time ] && { echo "time exists"; exit 4; }
t0=$(date +%s.%N); python3 src/init/prepE85.py B || exit 3; bk prepB $t0
d=$T/sites2/N2_T_R85_E_B; t=$(date +%s.%N)
( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout ${1:-120} $BN -f config.js -l fatal -p 0 -e ${2:-500} -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runB $t
echo "B $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R85_E_runB.time) used $($LG)"; echo RUNDONE_E85B
