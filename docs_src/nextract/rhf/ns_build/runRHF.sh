#!/bin/bash
# RHF (section 54): K3P2 pair on the section 53 B config (cnevena-0 parameter copy, mode 3 + NORG +
# n_safetynet_conserve=2, veg_rm_n_release=1, n_cut_cn_neutral=1, thawfrac_decomp=1), A rh_frozen_mode=0, B =1 (existing option, no code
# change; binary binP29CNN = the section 52 binary), yearly outputs + monthly column NETNMIN/RHSOM/NIMMOB, CNN_DIAG=1 (stderr only);
# new site dirs and new restart copies. A must reproduce section 53 N2_T_TFD_B (checked in an54.py). Cap 0.02 core-h.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py
LG=src/rhf/ledgerRHF.py; CAP=0.02; D=src/rhf
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local b=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env ${5:+CNN_DIAG=$5} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $b -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for s in N2_T_RHF_A N2_T_RHF_B; do [ -e sites2/$s ] && { echo "exists $s"; exit 2; }; done
md5sum $BN; echo "start left $(left)s $(date +%T)"
for a in RHF_A:0 RHF_B:1; do n=${a%:*}; v=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=1 thawfrac_decomp=1 rh_frozen_mode=$v n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_TFD_B/norg/cmt_norg.txt && echo "$n cmt_norg same as TFD_B" || exit 3
  python3 $D/mk_rhf.py $n || exit 3
done
diff -rq sites2/N2_T_RHF_A/params sites2/N2_T_TFD_B/params && diff -rq sites2/N2_T_RHF_B/params sites2/N2_T_TFD_B/params && echo "A,B params = section 53 TFD_B (cnevena 0) copy"
diff <(sed "s/RHF_A/X/g" sites2/N2_T_RHF_A/config.js) <(sed "s/TFD_B/X/g" sites2/N2_T_TFD_B/config.js); echo "(A vs TFD_B config diff above: only rh_frozen_mode 0 expected (key absent in TFD_B))"
diff <(sed "s/RHF_A/X/g" sites2/N2_T_RHF_A/config.js) <(sed "s/RHF_B/X/g" sites2/N2_T_RHF_B/config.js); echo "(A vs B config diff above)"
cmp sites2/N2_T_RHF_A/restart_in/restart-eq.nc sites2/N2_T_TFD_B/restart_in/restart-eq.nc && cmp sites2/N2_T_RHF_B/restart_in/restart-eq.nc sites2/N2_T_TFD_B/restart_in/restart-eq.nc && echo "restart_in copies identical to the section 48/50/52/53 start"
grep -c ",m," sites2/N2_T_RHF_A/spec.csv
l=$(( $(left) / 2 - 1 )); [ $l -ge 28 ] || { echo "SKIP pair (left $(left)s)"; exit 0; }
echo "pair limit $l s each, start $(date +%T)"
( rs $BN sites2/N2_T_RHF_A "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & ( rs $BN sites2/N2_T_RHF_B "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & wait
for a in RHF_A RHF_B; do tail -n2 sites2/N2_T_$a/run.log; cat out/N2_T_$a.time; done
python3 $LG --append "RHF K3P2 pair sp200 section 53 B config, rh_frozen_mode 0 vs 1 (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo RHFDONE
