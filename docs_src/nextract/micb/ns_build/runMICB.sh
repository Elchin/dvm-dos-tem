#!/bin/bash
# MICB (section 58): single-lever K3P2 runs on the section 53 B config (cnevena-0 parameter copy, mode 3 + NORG + n_safetynet_conserve=2,
# veg_rm_n_release=1, n_cut_cn_neutral=1, thawfrac_decomp=1, rh_frozen_mode=0): N2_T_MICB_B (micbnup x1, baseline rerun with layer-resolved NETNMIN/NIMMOB,
# must reproduce N2_T_RHF_A = section 53 B), N2_T_MICB_8 (x0.8), N2_T_MICB_65 (x0.65), CMT06 micbnup only, in the site PARAMETER COPIES.
# Binary binP29CNN (= section 52/54 binary), same restart-eq.nc as section 53 B (new copies), yearly+monthly outputs, CNN_DIAG=1. Cap 0.03 core-h.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py
LG=src/micb/ledgerMICB.py; CAP=0.03; D=src/micb
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local b=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env ${5:+CNN_DIAG=$5} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $b -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for s in N2_T_MICB_B N2_T_MICB_8 N2_T_MICB_65; do [ -e sites2/$s ] && { echo "exists $s"; exit 2; }; done
md5sum $BN; echo "start left $(left)s $(date +%T)"
for a in MICB_B:1.0 MICB_8:0.8 MICB_65:0.65; do n=${a%:*}; v=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=0 n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt && echo "$n cmt_norg same as TFD_B" || exit 3
  python3 $D/mk_micb.py $n $v || exit 3
done
for n in MICB_B MICB_8 MICB_65; do echo "== $n params vs section 53 TFD_B params:"; diff -r sites2/N2_T_$n/params sites2/N2_T_TFD_B/params | cut -c1-160; done
for n in MICB_8 MICB_65; do diff <(sed "s/$n/X/g" sites2/N2_T_$n/config.js) <(sed "s/MICB_B/X/g" sites2/N2_T_MICB_B/config.js) && echo "$n config = MICB_B config"; done
diff <(sed "s/MICB_B/X/g" sites2/N2_T_MICB_B/config.js) <(sed "s/RHF_A/X/g" sites2/N2_T_RHF_A/config.js) && echo "MICB_B config = RHF_A config"
for n in MICB_B MICB_8 MICB_65; do cmp sites2/N2_T_$n/restart_in/restart-eq.nc sites2/N2_T_TFD_B/restart_in/restart-eq.nc && echo "$n restart_in copy identical to the section 48-54 start"; done
l=$(( $(left) / 3 - 1 )); [ $l -ge 28 ] || { echo "SKIP (left $(left)s)"; exit 0; }
echo "limit $l s each, start $(date +%T)"
for n in MICB_B MICB_8 MICB_65; do ( rs $BN sites2/N2_T_$n "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & done; wait
for a in MICB_B MICB_8 MICB_65; do tail -n2 sites2/N2_T_$a/run.log | cut -c1-200; cat out/N2_T_$a.time; done
python3 $LG --append "MICB K3P2 sp200 section 53 B config, CMT06 micbnup x1 (layered baseline rerun) / x0.8 / x0.65 (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo MICBDONE
