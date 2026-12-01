#!/bin/bash
# §84 item 3 BAPC: mechanical check of the bnf_avln_cap feedback: F1 A eq +310 yr from a COPY of the same §81 extended restart as the F1SPIN baseline (N2_T_R81_S_FA restart-eq.nc, eq year 1500), binR81, TEM_EQ_FROM_RESTART=1, config copy with only bnf_avln_cap=2 added. HARD cap 0.03 core-h = 108 s summed walls (prep + run + analysis). Run timeout 85 s (baseline 66.4 s).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR84.py BAPC"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R84_B_$1.time; }
t0=$(date +%s.%N); python3 src/init/prepT84.py CAP2 --src N2_T_R81_S_FA --restart eq --prefix B --spec same --nc eq --set bnf_avln_cap=2 || exit 3; bk prep $t0
d=$T/sites2/N2_T_R84_B_CAP2
t=$(date +%s.%N); ( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 85 $BN -f config.js -l fatal -p 0 -e 310 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk run $t
echo "CAP2 $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R84_B_run.time) used $($LG)"; echo RUNDONE_B84
