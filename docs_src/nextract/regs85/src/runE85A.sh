#!/bin/bash
# §85 item 2 EQ segment A: F1 A from scratch, pr100 + eq500, binR81 (the baseline's extension binary), lowered bnf_asym. Cap 0.12 core-h = 432 s summed walls over A, B, analysis. Run timeout: argument 1 (s).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR85.py EQ"
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R85_E_$1.time; }
[ -e $T/out/N2_T_R85_E_runA.time ] && { echo "time exists"; exit 4; }
t0=$(date +%s.%N); python3 src/init/prepE85.py A || exit 3; bk prepA $t0
d=$T/sites2/N2_T_R85_E_A; t=$(date +%s.%N)
( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout ${1:-230} $BN -f config.js -l fatal -p 100 -e 500 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runA $t
echo "A $(tail -n1 $d/run.log) $(cat $T/out/N2_T_R85_E_runA.time) used $($LG)"; echo RUNDONE_E85A
