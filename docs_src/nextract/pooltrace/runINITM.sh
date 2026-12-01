#!/bin/bash
# INITM run (section 72): pr100+eq1000 on N2_T_INITM_P1 then sp200 on a fresh site INITM_P1S from a COPY of its restart-eq (section 60 output spec). 1 core, sequential, cap 0.07 core-h with pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP71; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/init/ledgerINITM.py; CAP=0.07
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 pp=$3 ee=$4 ss=$5 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p $pp -e $ee -s $ss -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
[ -e sites2/N2_T_INITM_P1/output ] && ls sites2/N2_T_INITM_P1/output | grep -q restart && { echo "output exists"; exit 2; }
md5sum $BN; EST=185; echo "pre-check: est $EST s (build 142-144 s idle + sp200 32-50 s) vs left $(left) s"; [ $(left) -ge $EST ] || { echo "SKIP: estimate over cap"; exit 0; }
l1=$(( $(left) - 60 )); echo "build limit $l1 s, start $(date +%T)"
rs sites2/N2_T_INITM_P1 $l1 100 1000 0; tail -n2 sites2/N2_T_INITM_P1/run.log | cut -c1-150; cat out/N2_T_INITM_P1.time
python3 $LG --append "stage 1: build pr100+eq1000 INIT_P1 (F1 config, initsoln 7600 on the parameter copy), restart_from empty (binP71)" > /dev/null; echo "used $(python3 $LG) left $(left)s"
grep -q "EXIT=0" sites2/N2_T_INITM_P1/run.log || { echo "BUILD FAILED/TIMEOUT: no sp stage"; exit 5; }
l2=$(left); [ $l2 -gt 90 ] && l2=90; [ $l2 -ge 50 ] || { echo "SKIP sp: left $l2 < 50 s"; exit 0; }
n=INITM_P1S
[ -e sites2/N2_T_$n ] && { echo "exists $n"; exit 2; }
python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=1 nimmob_thawshare=1 n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused; mkdir sites2/N2_T_$n/restart_in
cp sites2/N2_T_INITM_P1/output/restart-eq.nc sites2/N2_T_$n/restart_in/restart-eq.nc; cmp sites2/N2_T_INITM_P1/output/restart-eq.nc sites2/N2_T_$n/restart_in/restart-eq.nc || exit 3
python3 src/remap/mk_remap.py $n 1.0 > /dev/null || exit 3
python3 src/init/mk_init.py $n 7600 || exit 3
for f in cmt_bgcsoil.txt cmt_bgcvegetation.txt cmt_calparbgc.txt; do cmp sites2/N2_T_$n/params/$f sites2/N2_T_INITM_P1/params/$f || { echo "PARAM MISMATCH $f"; exit 3; }; done
md5sum sites2/N2_T_$n/restart_in/restart-eq.nc
rs sites2/N2_T_$n $l2 0 0 200; tail -n2 sites2/N2_T_$n/run.log | cut -c1-150; cat out/N2_T_$n.time; md5sum sites2/N2_T_$n/output/restart-sp.nc
python3 $LG --append "stage 2: sp200 scoring INITM_P1S from a copy of the INIT_P1 restart-eq (section 60 output spec, binP71)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo INITDONE
