#!/bin/bash
# ROOTTF arm (section 74): usage runRTF.sh TAG ACCESS MODE1(0|1). Fresh sites N2_T_RTF_<TAG> (pr100+eq1000) and N2_T_RTF_<TAG>S (sp200 from a COPY of its restart-eq) = INITA recipe (section 71) [+ nimmob_thawshare 1] + roottf_access ACCESS, binROOTTF.
# 1 core, sequential; cap 0.30 core-h (all ROOTTF runs) with pre-check. Parameter copies only (mk_norg.py tlk copies NL_P01_S; mkpar.py edits the copy).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binROOTTF; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; D=src/rbld; LG=src/init/ledgerRTF.py
TAG=$1; A=$2; M1=$3; V=7600; n=RTF_$TAG; EXTRA="roottf_access=$A"; [ "$M1" = 1 ] && EXTRA="$EXTRA nimmob_thawshare=1"
left() { python3 -c "print(int((0.30 - $(python3 $LG)) * 3600))"; }
[ -e sites2/N2_T_$n ] && { echo "exists $n"; exit 2; }; [ -e sites2/N2_T_${n}S ] && { echo "exists ${n}S"; exit 2; }
rs() { local d=$1 lim=$2 pp=$3 ee=$4 ss=$5 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p $pp -e $ee -s $ss -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
EST=195; echo "pre-check $n: est $EST s vs left $(left) s"; [ $(left) -ge $EST ] || { echo "SKIP: estimate over cap"; exit 0; }
BASE="soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=1"
python3 $M tlk $n $BASE $EXTRA n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt && echo "$n cmt_norg same as TFD_B" || exit 3
mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused
python3 $D/mk_rbld.py $n || exit 3
python3 src/init/mk_init.py $n $V || exit 3
echo "== $n params vs RBLD_F1:"; diff -r sites2/N2_T_$n/params sites2/N2_T_RBLD_F1/params | cut -c1-120
echo "== config diff vs INITA_P1 (name-normalised):"; diff <(sed "s/$n/X/g" sites2/N2_T_$n/config.js) <(sed "s/INITA_P1/X/g" sites2/N2_T_INITA_P1/config.js)
md5sum $BN; l1=$(( $(left) - 60 )); echo "build limit $l1 s, start $(date +%T)"
rs sites2/N2_T_$n $l1 100 1000 0; tail -n2 sites2/N2_T_$n/run.log | cut -c1-150; cat out/N2_T_$n.time
python3 $LG --append "$TAG stage 1: build pr100+eq1000 $n (INITA recipe, roottf_access $A, mode1 $M1, binROOTTF)" > /dev/null; echo "used $(python3 $LG) left $(left)s"
grep -q "EXIT=0" sites2/N2_T_$n/run.log || { echo "BUILD FAILED/TIMEOUT: no sp stage"; exit 5; }
l2=$(left); [ $l2 -gt 90 ] && l2=90; [ $l2 -ge 50 ] || { echo "SKIP sp: left $l2 < 50 s"; exit 0; }
s=${n}S
python3 $M tlk $s $BASE $EXTRA n_org_param_file=$T/sites2/N2_T_$s/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$s/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
mv sites2/N2_T_$s/restart_in sites2/N2_T_$s/restart_in_template_unused; mkdir sites2/N2_T_$s/restart_in
cp sites2/N2_T_$n/output/restart-eq.nc sites2/N2_T_$s/restart_in/restart-eq.nc; cmp sites2/N2_T_$n/output/restart-eq.nc sites2/N2_T_$s/restart_in/restart-eq.nc || exit 3
python3 src/remap/mk_remap.py $s 1.0 > /dev/null || exit 3
python3 src/init/mk_init.py $s $V || exit 3
for f in cmt_bgcsoil.txt cmt_bgcvegetation.txt cmt_calparbgc.txt; do cmp sites2/N2_T_$s/params/$f sites2/N2_T_$n/params/$f || { echo "PARAM MISMATCH $f"; exit 3; }; done
md5sum sites2/N2_T_$s/restart_in/restart-eq.nc
rs sites2/N2_T_$s $l2 0 0 200; tail -n2 sites2/N2_T_$s/run.log | cut -c1-150; cat out/N2_T_$s.time; md5sum sites2/N2_T_$s/output/restart-sp.nc
python3 $LG --append "$TAG stage 2: sp200 scoring $s from a copy of the $n restart-eq (section 60 output spec, binROOTTF)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo RTFDONE $TAG
