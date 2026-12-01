#!/bin/bash
# REBUILD stage 2 (section 62): fresh scoring sites N2_T_RBLD_S1 / N2_T_RBLD_S0 (section 60 config + output spec) started from the NEW restart-eq.nc of builds F1 / F0 (copies; template restart_in moved aside, nothing overwritten); sp200, 2 parallel.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/rbld/ledgerRBLD.py; CAP=0.20
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for s in N2_T_RBLD_S1 N2_T_RBLD_S0; do [ -e sites2/$s ] && { echo "exists $s"; exit 2; }; done
l=$(( $(left) / 2 - 1 )); [ $l -gt 80 ] && l=80; echo "left $(left)s limit $l s each, start $(date +%T)"; [ $l -ge 45 ] || { echo "SKIP: limit $l < 45 s (cap)"; exit 0; }
for a in S1:1:F1 S0:0:F0; do IFS=: read s v f <<< "$a"; n=RBLD_$s
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=$v n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt || exit 3
  mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused; mkdir sites2/N2_T_$n/restart_in
  cp sites2/N2_T_RBLD_$f/output/restart-eq.nc sites2/N2_T_$n/restart_in/restart-eq.nc; cmp sites2/N2_T_RBLD_$f/output/restart-eq.nc sites2/N2_T_$n/restart_in/restart-eq.nc || exit 3
  python3 src/remap/mk_remap.py $n 1.0 || exit 3
  diff -r sites2/N2_T_$n/params sites2/N2_T_TFD_B/params | cut -c1-160
  grep -n "restart_from\|layer_n_remap_fix" sites2/N2_T_$n/config.js
done
md5sum sites2/N2_T_RBLD_S1/restart_in/restart-eq.nc sites2/N2_T_RBLD_S0/restart_in/restart-eq.nc
for n in RBLD_S1 RBLD_S0; do ( rs sites2/N2_T_$n $l ) & done; wait
for a in RBLD_S1 RBLD_S0; do tail -n2 sites2/N2_T_$a/run.log | cut -c1-200; cat out/N2_T_$a.time; md5sum sites2/N2_T_$a/output/restart-sp.nc; done
python3 $LG --append "stage 2: sp200 scoring from the new restart-eq of F1 (S1, layer_n_remap_fix 1) and F0 (S0, 0), section 60 output spec (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo RBLD2DONE
