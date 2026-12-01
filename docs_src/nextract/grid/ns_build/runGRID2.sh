#!/bin/bash
# GRID stage 2 (section 65): usage runGRID2.sh K1 K2 ...  fresh scoring sites N2_T_GRID_B<K>S (section 60 config + output spec, same arm parameter edits) from COPIES of the new restart-eq.nc of build GRID_B<K>; sp200, all given arms in parallel (<= 4); cap pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/grid/ledgerGRID.py; CAP=0.55; ARMS="$@"; N=$#; [ $N -le 4 ] || { echo "max 4"; exit 2; }
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
declare -A AG=([1]="1.0 0.8 0.3" [5]="1.0 0.8 0.3" [2]="0.6 0.48 0.18" [6]="0.6 0.48 0.18" [3]="0.35 0.28 0.105" [7]="0.35 0.28 0.105" [4]="0.2 0.16 0.06" [8]="0.2 0.16 0.06")
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
l=$(( $(left) / N )); [ $l -gt 90 ] && l=90; echo "arms $ARMS left $(left)s limit $l s each, start $(date +%T)"; [ $l -ge 45 ] || { echo "SKIP: limit $l < 45 s (cap)"; exit 0; }
for k in $ARMS; do n=GRID_B${k}S; b=GRID_B$k; [ -e sites2/N2_T_$n ] && { echo "exists $n"; exit 2; }; [ -e sites2/N2_T_$b/output/restart-eq.nc ] || { echo "no restart-eq for $b"; exit 2; }
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=1 n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt ${AG[$k]} 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_$b/norg/cmt_norg.txt || exit 3
  mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused; mkdir sites2/N2_T_$n/restart_in
  cp sites2/N2_T_$b/output/restart-eq.nc sites2/N2_T_$n/restart_in/restart-eq.nc; cmp sites2/N2_T_$b/output/restart-eq.nc sites2/N2_T_$n/restart_in/restart-eq.nc || exit 3
  python3 src/remap/mk_remap.py $n 1.0 > /dev/null || exit 3
  python3 src/grid/mk_grid.py $n B$k > /dev/null || exit 3
  for f in cmt_bgcsoil.txt cmt_bgcvegetation.txt cmt_calparbgc.txt; do cmp sites2/N2_T_$n/params/$f sites2/N2_T_$b/params/$f || { echo "PARAM MISMATCH $n $f"; exit 3; }; done
  diff <(sed "s/GRID_B${k}S/X/g" sites2/N2_T_$n/config.js) <(sed "s/GRID_B${k}/X/g" sites2/N2_T_$b/config.js) | grep "^[<>]" | cut -c1-140
done
for k in $ARMS; do md5sum sites2/N2_T_GRID_B${k}S/restart_in/restart-eq.nc; done
for k in $ARMS; do ( rs sites2/N2_T_GRID_B${k}S $l ) & done; wait
for k in $ARMS; do echo "B${k}S: $(tail -n1 sites2/N2_T_GRID_B${k}S/run.log | cut -c1-100) $(cat out/N2_T_GRID_B${k}S.time) $(md5sum sites2/N2_T_GRID_B${k}S/output/restart-sp.nc | cut -c1-32)"; done
python3 $LG --append "stage 2: sp200 scoring B$(echo $ARMS | tr ' ' ',B') from copies of the new restart-eq (section 60 output spec, binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo GRID2DONE_$(echo $ARMS | tr ' ' _)
