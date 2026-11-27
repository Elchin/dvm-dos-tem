#!/bin/bash
# VEGLEAK (section 43) run 1: K3P2 (Toolik-prod sp200, mode 3 + NORG) with the monthly NSB diagnostic, pre-fix physics.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/vegleak/ledgerVL.py; CAP=0.05
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && NSBAL_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
NG="soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1"
a=$1; B=$2; python3 $M tlk $a $NG n_org_param_file=$T/sites2/N2_T_$a/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$a/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
l=$(( $(left) - 5 )); [ $l -ge 60 ] || { echo "SKIP $a (left $(left)s)"; exit 0; }; [ $l -gt 75 ] && l=75
rs $B sites2/N2_T_$a "-p 0 -e 0 -s 200 -t 0 -n 0" $l; tail -2 sites2/N2_T_$a/run.log
grep "^NSB " sites2/N2_T_$a/run.log > dataN2/nsb_$a.txt; wc -l dataN2/nsb_$a.txt
python3 $LG --append "VEGLEAK $a K3P2 sp200 ($(basename $B), NSB diag)" > /dev/null; echo "left $(left)s"
