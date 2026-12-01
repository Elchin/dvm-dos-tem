#!/bin/bash
# DIAGP0 (section 69) prep: fresh sites N2_T_DIAG_B6 (diag_layer_nstate 1) and N2_T_DIAG_B6I (switch absent = off) = section 65 B6 recipe (parameter copies, restart_from empty). No run.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; D=src/rbld; G=src/grid
for n in DIAG_B6 DIAG_B6I; do [ -e sites2/N2_T_$n ] && { echo "exists $n"; exit 2; }; done
for a in DIAG_B6:diag_layer_nstate=1 DIAG_B6I:; do n=${a%%:*}; x=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=1 $x n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 0.6 0.48 0.18 3 2.0 0.20 1 > /dev/null || exit 3
  mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused
  python3 $D/mk_rbld.py $n || exit 3
  python3 $G/mk_grid.py $n B6 > /dev/null || exit 3
  echo "== $n params vs GRID_B6:"; diff -r sites2/N2_T_$n/params sites2/N2_T_GRID_B6/params && echo "params identical"; cmp sites2/N2_T_$n/norg/cmt_norg.txt sites2/N2_T_GRID_B6/norg/cmt_norg.txt && echo "norg identical"; cmp sites2/N2_T_$n/spec.csv sites2/N2_T_GRID_B6/spec.csv && echo "spec identical"
  echo "-- config diff vs GRID_B6 (name-normalised):"; diff <(sed "s/$n/X/g" sites2/N2_T_$n/config.js) <(sed "s/GRID_B6/X/g" sites2/N2_T_GRID_B6/config.js) && echo "config identical"
done
