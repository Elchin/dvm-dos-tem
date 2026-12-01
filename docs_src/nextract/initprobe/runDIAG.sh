#!/bin/bash
# DIAGP0 run (section 69): binP69DIAG (HEAD + diag_layer_nstate). (a) identity: N2_T_DIAG_B6I, switch absent, pr100+eq100; (b) diag: N2_T_DIAG_B6, switch 1, pr100+eq600 with DIAG_LN window y575-595. 1 core each, parallel. Cap 0.08 core-h with pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP69DIAG; LG=src/diag/ledgerDIAG.py; CAP=0.08
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 pp=$3 ee=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 DIAG_LN_Y0=575 DIAG_LN_Y1=595 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p $pp -e $ee -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for n in DIAG_B6 DIAG_B6I; do [ -e sites2/N2_T_$n/output ] && ls sites2/N2_T_$n/output | grep -q restart && { echo "output exists $n"; exit 2; }; done
md5sum $BN; EST=$(( 150 + 45 )); echo "pre-check: est $EST s (diag 700 yr ~150 s, identity 200 yr ~45 s) vs left $(left) s"; [ $(left) -ge $EST ] || { echo "SKIP: estimate over cap"; exit 0; }
l1=$(( $(left) - 60 )); [ $l1 -gt 200 ] && l1=200; l2=60; echo "limits diag $l1 s identity $l2 s, start $(date +%T)"
( rs sites2/N2_T_DIAG_B6 $l1 100 600 ) & ( rs sites2/N2_T_DIAG_B6I $l2 100 100 ) & wait
for n in DIAG_B6 DIAG_B6I; do echo "$n: $(tail -n1 sites2/N2_T_$n/run.log | cut -c1-100) $(cat out/N2_T_$n.time)"; done
python3 $LG --append "runs: identity pr100+eq100 (switch absent) and diag pr100+eq600 (diag_layer_nstate 1, window y575-595), B6 config, binP69DIAG" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo DIAGDONE
