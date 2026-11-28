#!/bin/bash
# REMAP (section 60) prep + 3-year smoke of arm B (spec check). Section 53 B config (cnevena-0 parameter copy, mode 3 + NORG + n_safetynet_conserve=2, veg_rm_n_release=1,
# n_cut_cn_neutral=1, thawfrac_decomp=1, rh_frozen_mode=0) == N2_T_MICB_B == N2_T_RHF_A config; arm A layer_n_remap_fix=0, arm B =1.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; D=src/remap; LG=$D/ledgerREMAP.py
for s in N2_T_REMAP_A N2_T_REMAP_B; do [ -e sites2/$s ] && { echo "exists $s"; exit 2; }; done
for a in REMAP_A:0 REMAP_B:1; do n=${a%:*}; v=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 layer_n_remap_fix=$v n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt && echo "$n cmt_norg same as TFD_B" || exit 3
  python3 $D/mk_remap.py $n 1.0 || exit 3
done
for n in REMAP_A REMAP_B; do echo "== $n params vs section 53 TFD_B params:"; diff -r sites2/N2_T_$n/params sites2/N2_T_TFD_B/params | cut -c1-160; cmp sites2/N2_T_$n/restart_in/restart-eq.nc sites2/N2_T_TFD_B/restart_in/restart-eq.nc && echo "$n restart_in copy identical to the section 48-54 start"; done
echo "== config diffs (A vs RHF_A, B vs A):"
diff <(sed "s/REMAP_A/X/g" sites2/N2_T_REMAP_A/config.js) <(sed "s/RHF_A/X/g" sites2/N2_T_RHF_A/config.js)
diff <(sed "s/REMAP_B/X/g" sites2/N2_T_REMAP_B/config.js) <(sed "s/REMAP_A/X/g" sites2/N2_T_REMAP_A/config.js)
grep -n "layer_n_remap_fix\|layer_bookkeep" sites2/N2_T_REMAP_A/config.js sites2/N2_T_REMAP_B/config.js
# smoke: arm B, 3 years, then move the output aside (no rm)
cd sites2/N2_T_REMAP_B; t0=$(date +%s)
( env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 20 $BN -f config.js -l fatal -p 0 -e 0 -s 3 -t 0 -n 0 > run_smoke.log 2>&1; echo EXIT=$? >> run_smoke.log )
echo WALL=$(( $(date +%s) - t0 )) > $T/out/N2_T_REMAP_B_smoke.time; tail -n3 run_smoke.log | cut -c1-200
ls output | head -50
python3 - <<PY
import netCDF4 as nc
for v,f in (("ORGN","yearly"),("SOMA","yearly"),("AVLN","yearly"),("SOMRAWC","yearly"),("NETNMIN","monthly"),("NIMMOB","monthly"),("RHSOM","monthly")):
    x=nc.Dataset("output/%s_%s_sp.nc"%(v,f)); print(v,f,x.variables[v].shape)
PY
mv output output_smoke3y; mkdir output
cd $T; echo "used $(python3 $LG)"
