#!/bin/bash
# §85 item 2 baseline net-min probe (booked in the EQ cap): F1 A eq +25 yr from a COPY of N2_T_R81_S_FA restart-eq.nc (eq year 1500; baseline bnf_asym 0.6, all keys as written) with bageq_diag 1 added (output only), binR81, TEM_EQ_FROM_RESTART=1, to give the F1 baseline net N mineralisation (raw / post) in the eq stage for the L1-5 comparison. Years 5-24 are scored.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR85.py EQ"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R85_E_$1.time; }
[ -e $T/out/N2_T_R85_E_runBL.time ] && { echo "time exists"; exit 4; }
python3 -c "import sys; sys.exit(0 if 0.12 - $($LG) >= 0.0035 else 1)" || { echo "SKIP (cap guard, used $($LG))"; exit 5; }
t0=$(date +%s.%N); python3 src/init/prepT85.py BL --src N2_T_R81_S_FA --restart eq --prefix E --spec same --nc eq --set bageq_diag=1 | cut -c1-120 || exit 3; bk prepBL $t0
d=$T/sites2/N2_T_R85_E_BL; t=$(date +%s.%N)
( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 12 $BN -f config.js -l fatal -p 0 -e 25 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runBL $t
echo "BL $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R85_E_runBL.time) used $($LG)"; echo RUNDONE_E85BL
