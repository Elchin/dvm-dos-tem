#!/bin/bash
# GRID (section 65) prep: eight fresh build sites N2_T_GRID_B1..B8 on the section 53 B config (= section 62 F1, layer_n_remap_fix 1), parameter copies only, restart_from empty, NO run.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; D=src/rbld; G=src/grid
for k in 1 2 3 4 5 6 7 8; do [ -e sites2/N2_T_GRID_B$k ] && { echo "exists GRID_B$k"; exit 2; }; done
declare -A AG=([1]="1.0 0.8 0.3" [5]="1.0 0.8 0.3" [2]="0.6 0.48 0.18" [6]="0.6 0.48 0.18" [3]="0.35 0.28 0.105" [7]="0.35 0.28 0.105" [4]="0.2 0.16 0.06" [8]="0.2 0.16 0.06")
for k in 1 2 3 4 5 6 7 8; do n=GRID_B$k
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=1 n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt ${AG[$k]} 3 2.0 0.20 1 > /dev/null || exit 3
  mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused
  python3 $D/mk_rbld.py $n || exit 3
  python3 $G/mk_grid.py $n B$k || exit 3
done
for k in 1 5; do echo "== GRID_B$k norg vs F1:"; diff sites2/N2_T_GRID_B$k/norg/cmt_norg.txt sites2/N2_T_RBLD_F1/norg/cmt_norg.txt && echo identical; done
for k in 1 2 3 4 5 6 7 8; do n=GRID_B$k; echo "== $n params vs RBLD_F1 params:"; diff -r sites2/N2_T_$n/params sites2/N2_T_RBLD_F1/params | cut -c1-110; echo "-- $n a_p:"; sed -n 4p sites2/N2_T_$n/norg/cmt_norg.txt; done
echo "== config diffs GRID_B1 vs RBLD_F1:"; diff <(sed "s/GRID_B1/X/g" sites2/N2_T_GRID_B1/config.js) <(sed "s/RBLD_F1/X/g" sites2/N2_T_RBLD_F1/config.js); for k in 2 3 4 5 6 7 8; do cmp <(sed "s/GRID_B$k/X/g" sites2/N2_T_GRID_B$k/config.js) <(sed "s/GRID_B1/X/g" sites2/N2_T_GRID_B1/config.js) && echo "B$k config == B1"; done
echo "== spec vs RBLD_F1:"; for k in 1 8; do cmp sites2/N2_T_GRID_B$k/spec.csv sites2/N2_T_RBLD_F1/spec.csv && echo "B$k spec identical"; done
echo "used $(python3 src/grid/ledgerGRID.py)"
