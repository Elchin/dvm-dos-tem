#!/bin/bash
# M1RND (section 75) prep: three fresh sites, config and parameters as prepINITM.sh (INITM = INITA + nimmob_thawshare 1): N2_T_M1RND_M1 (the 1000-yr eq with the accumulator on),
# N2_T_M1RND_IDA and N2_T_M1RND_IDB (short off-identity runs of binP71 and binM1RND). No run.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; D=src/rbld; V=7600
for n in M1RND_M1 M1RND_IDA M1RND_IDB; do
[ -e sites2/N2_T_$n ] && { echo "exists $n"; exit 2; }
python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=1 nimmob_thawshare=1 n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit
python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt || exit 3
mv sites2/N2_T_$n/restart_in sites2/N2_T_$n/restart_in_template_unused
python3 $D/mk_rbld.py $n || exit 3
python3 src/init/mk_init.py $n $V || exit 3
echo "== $n: params vs INITM_P1:"; diff -r sites2/N2_T_$n/params sites2/N2_T_INITM_P1/params | cut -c1-120
echo "== $n: config vs INITM_P1 (name-normalised):"; diff <(sed "s/$n/X/g" sites2/N2_T_$n/config.js) <(sed "s/INITM_P1/X/g" sites2/N2_T_INITM_P1/config.js) && echo "config identical"
cmp sites2/N2_T_$n/spec.csv sites2/N2_T_INITM_P1/spec.csv && echo "spec identical"
done
echo PREPDONE
