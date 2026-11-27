#!/bin/bash
# CNNEUT (section 52): (1) switch-off identity of binP29CNN (n_cut_cn_neutral built, default 0) vs binP29VRN on the
# section 45/50 level-0 identity configs (Toolik-prod sp20 modes 0 and 3; references N2_T_VRNI0 / N2_T_VRNI3 =
# binP29VRN outputs), new dirs; (2) K3P2 pair on the section 50 B config (cnevena-0 parameter copy, mode 3 + NORG +
# n_safetynet_conserve=2, veg_rm_n_release=1), A n_cut_cn_neutral=0, B =1, yearly-only per-part outputs, CNN_DIAG=1
# (stderr only), no NSBAL_DIAG; new site dirs and new restart copies; (3) Hg S sp20 mode 0 identity of binNXCNN vs
# section 42 N2_ngi0new_S if >= 11 s remain. Hard cap 0.02 core-h (ledgerCNN.py).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; BH=$T/bins/binNXCNN; M=src/norg/mk_norg.py; M0=src/nextract2/mk_ne2.py; MP=src/norg/mkpar.py
LG=src/cnneut/ledgerCNN.py; ID=src/nextract/ident_ne.py; CAP=0.02; D=src/cnneut
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local b=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env ${5:+CNN_DIAG=$5} OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $b -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for s in N2_T_CNNI0 N2_T_CNNI3 N2_T_CNN_A N2_T_CNN_B N2_cnni0_S; do [ -e sites2/$s ] && { echo "exists $s"; exit 2; }; done
echo "start left $(left)s $(date +%T)"
python3 $M0 tlk CNNI0 soil_giveup_diag=1 soil_negpool_fix=1 n_safetynet_conserve=0 > /dev/null || exit 3
python3 $M0 tlk CNNI3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_safetynet_conserve=0 > /dev/null || exit 3
for m in 0 3; do diff <(sed "s/CNNI$m/X/g" sites2/N2_T_CNNI$m/config.js) <(sed "s/VRNI$m/X/g" sites2/N2_T_VRNI$m/config.js) > /dev/null && cmp -s sites2/N2_T_CNNI$m/spec.csv sites2/N2_T_VRNI$m/spec.csv && diff -rq sites2/N2_T_CNNI$m/params sites2/N2_T_VRNI$m/params > /dev/null && echo "CNNI$m config/spec/params same as VRNI$m" || { echo "CNNI$m differs from VRNI$m"; exit 3; }; done
A20="-p 0 -e 0 -s 20 -t 0 -n 0"; ( rs $BN sites2/N2_T_CNNI0 "$A20" 8 "" ) & ( rs $BN sites2/N2_T_CNNI3 "$A20" 8 "" ) & wait
: > $D/ident_cnn.txt
for m in 0 3; do echo "Toolik-prod sp20 mode $m level 0, n_cut_cn_neutral absent (=0): binP29CNN vs binP29VRN (N2_T_VRNI$m)"; python3 $ID sites2/N2_T_CNNI$m/output sites2/N2_T_VRNI$m/output 2>&1 | tail -2; done | tee -a $D/ident_cnn.txt
python3 $LG --append "CNNEUT switch-off identity Toolik-prod sp20 mode 0/3 (binP29CNN vs binP29VRN)" > /dev/null; echo "left $(left)s"
bad=$(grep -o "DIFF .*" $D/ident_cnn.txt | tr " " "\n" | grep ":" | grep -vc "^run_status.nc:total_runtime$"); [ "$bad" = "0" ] || { echo "IDENTITY FAILED ($bad): stop before the pair"; exit 5; }; echo "identity ok (run_status runtime excepted)"
for a in CNN_A:0 CNN_B:1; do n=${a%:*}; v=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=1 n_cut_cn_neutral=$v n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_VRN_B/norg/cmt_norg.txt && echo "$n cmt_norg same as VRN_B" || exit 3
  python3 $D/mk_cnn.py $n || exit 3
done
diff -rq sites2/N2_T_CNN_A/params sites2/N2_T_VRN_B/params && diff -rq sites2/N2_T_CNN_B/params sites2/N2_T_VRN_B/params && echo "A,B params = section 50 VRN_B (cnevena 0) copy"
diff <(sed "s/CNN_A/X/g" sites2/N2_T_CNN_A/config.js) <(sed "s/VRN_B/X/g" sites2/N2_T_VRN_B/config.js); echo "(A vs VRN_B config diff above: only n_cut_cn_neutral 0 expected)"
diff <(sed "s/CNN_A/X/g" sites2/N2_T_CNN_A/config.js) <(sed "s/CNN_B/X/g" sites2/N2_T_CNN_B/config.js); echo "(A vs B config diff above)"
cmp sites2/N2_T_CNN_A/restart_in/restart-eq.nc sites2/N2_T_VRN_B/restart_in/restart-eq.nc && cmp sites2/N2_T_CNN_B/restart_in/restart-eq.nc sites2/N2_T_VRN_B/restart_in/restart-eq.nc && echo "restart_in copies identical to the section 48/50 start"
grep -c ",m," sites2/N2_T_CNN_A/spec.csv
l=$(( $(left) / 2 - 1 )); [ $l -ge 27 ] || { echo "SKIP pair (left $(left)s)"; exit 0; }
echo "pair limit $l s each, start $(date +%T)"
( rs $BN sites2/N2_T_CNN_A "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & ( rs $BN sites2/N2_T_CNN_B "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & wait
for a in CNN_A CNN_B; do tail -n2 sites2/N2_T_$a/run.log; cat out/N2_T_$a.time; done
python3 $LG --append "CNNEUT K3P2 pair sp200 section 50 B config, n_cut_cn_neutral 0 vs 1 (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"
if [ $(left) -ge 11 ]; then
  python3 $M0 hg cnni0 "{\"soil_giveup_diag\": 1}" > /dev/null || exit 3
  diff <(sed "s/cnni0/X/g" sites2/N2_cnni0_S/config.js) <(sed "s/ngi0new/X/g" sites2/N2_ngi0new_S/config.js) && echo "cnni0 config = ngi0new"
  rs $BH sites2/N2_cnni0_S "-p 0 -e 0 -s 20 -t 0 -n 0" $(( $(left) - 1 )) ""
  echo "Hg S sp20 mode 0 (binNXCNN vs section 42 N2_ngi0new_S)" | tee -a $D/ident_cnn.txt
  python3 $ID sites2/N2_cnni0_S/output sites2/N2_ngi0new_S/output 2>&1 | tail -2 | tee -a $D/ident_cnn.txt
  python3 $LG --append "CNNEUT Hg S sp20 mode 0 identity (binNXCNN)" > /dev/null
else echo "SKIP Hg identity (left $(left)s)" | tee -a $D/ident_cnn.txt; fi
echo "used $(python3 $LG) $(date +%T)"; echo CNNDONE
