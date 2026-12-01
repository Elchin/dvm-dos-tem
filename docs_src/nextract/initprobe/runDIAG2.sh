#!/bin/bash
# DIAGP0 run 2 (section 69; first attempt wrote no CSV: stage name is "eq-run", fixed): binP69DIAGb, B6 config, pr100+eq45, N2_T_DIAG_E1 (diag_layer_nstate 1, window y0-45) and N2_T_DIAG_E0 (switch absent) = identity pair. 1 core each, parallel. Cap 0.08 core-h incl. run 1 (0.0550), pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP69DIAGb; LG=src/diag/ledgerDIAG.py; CAP=0.08
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 pp=$3 ee=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 DIAG_LN_Y0=0 DIAG_LN_Y1=45 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p $pp -e $ee -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
md5sum $BN; EST=$(( 2 * 36 )); echo "pre-check: est $EST s (2 x pr100+eq45 ~36 s) vs left $(left) s"; [ $(left) -ge $EST ] || { echo "SKIP: estimate over cap"; exit 0; }
l=$(( ($(left) - 8) / 2 )); [ $l -gt 55 ] && l=55; echo "limit $l s each, start $(date +%T)"
( rs sites2/N2_T_DIAG_E1 $l 100 45 ) & ( rs sites2/N2_T_DIAG_E0 $l 100 45 ) & wait
for n in DIAG_E1 DIAG_E0; do echo "$n: $(tail -n1 sites2/N2_T_$n/run.log | cut -c1-100) $(cat out/N2_T_$n.time)"; done
python3 $LG --append "runs 2: B6 config pr100+eq45 with diag_layer_nstate 1 (DIAG_E1) and absent (DIAG_E0), binP69DIAGb; run 1 (700 yr + 200 yr, binP69DIAG) wrote no CSV (stage name bug)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo DIAG2DONE
