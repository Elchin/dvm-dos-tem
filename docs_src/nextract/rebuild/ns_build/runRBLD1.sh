#!/bin/bash
# REBUILD stage 1 (section 62): the two builds in parallel (2 cores), pr100 + eq1000, binP29CNN, CNN_DIAG=1; limit from the cap with a reserve for stage 2.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; LG=src/rbld/ledgerRBLD.py; CAP=0.20
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 100 -e 1000 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for s in N2_T_RBLD_F1 N2_T_RBLD_F0; do [ -e sites2/$s/output ] && ls sites2/$s/output | grep -q restart && { echo "output exists $s"; exit 2; }; done
md5sum $BN; echo "start left $(left)s $(date +%T)"
l=$(( ($(left) - 90) / 2 )); echo "limit $l s each (reserve 90 s for stage 2)"; [ $l -ge 250 ] || { echo "SKIP: limit $l < 250 s (cap)"; exit 0; }
for n in RBLD_F1 RBLD_F0; do ( rs sites2/N2_T_$n $l ) & done; wait
for a in RBLD_F1 RBLD_F0; do tail -n2 sites2/N2_T_$a/run.log | cut -c1-200; cat out/N2_T_$a.time; done
python3 $LG --append "stage 1: builds pr100+eq1000 on the section 53 B config, layer_n_remap_fix 1 (F1) and 0 (F0 control), restart_from empty (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo RBLD1DONE
