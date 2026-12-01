#!/bin/bash
# REBUILD (section 62) prep: fresh sites N2_T_RBLD_F1 / N2_T_RBLD_F0 on the section 53 B config (parameter copies), restart_from "", no run.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; D=src/rbld
for s in N2_T_RBLD_F1 N2_T_RBLD_F0; do [ -e sites2/$s ] && { echo "exists $s"; exit 2; }; done
for a in RBLD_F1:1 RBLD_F0:0; do n=${a%:*}; v=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=$v n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt && echo "$n cmt_norg same as TFD_B" || exit 3
  mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused     # template copy, not used (restart_from "")
  python3 $D/mk_rbld.py $n || exit 3
done
for n in RBLD_F1 RBLD_F0; do echo "== $n params vs section 53 TFD_B params:"; diff -r sites2/N2_T_$n/params sites2/N2_T_TFD_B/params | cut -c1-160; done
echo "== config diffs vs REMAP_A (name-normalised):"
for n in RBLD_F0 RBLD_F1; do echo "-- $n"; diff <(sed "s/$n/X/g" sites2/N2_T_$n/config.js) <(sed "s/REMAP_A/X/g" sites2/N2_T_REMAP_A/config.js); done
echo "used $(python3 $D/ledgerRBLD.py)"
