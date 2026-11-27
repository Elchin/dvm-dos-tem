#!/bin/bash
# VEGRMN (section 50): (1) switch-off identity of binP29VRN (veg_rm_n_release built, default 0) vs the pre-change
# binP29CS2 on the section 45 level-0 identity configs (Toolik-prod sp20 modes 0 and 3; references N2_T_CS2I0N /
# N2_T_CS2I3N = binP29CS2 outputs), new dirs; (2) K3P2 pair on the cnevena-0 parameter copy (section 48 B config:
# mode 3 + NORG + n_safetynet_conserve=2), A veg_rm_n_release=0, B =1, monthly per-part outputs. New site dirs and
# new restart copies (mk_norg.py / mk_ne2.py), fresh outputs. Hard cap 0.02 core-h (ledgerVRN.py).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29VRN; M=src/norg/mk_norg.py; M0=src/nextract2/mk_ne2.py; MP=src/norg/mkpar.py
LG=src/vegrmn/ledgerVRN.py; ID=src/nextract/ident_ne.py; CAP=0.02; D=src/vegrmn
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 a=$2 lim=$3 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && NSBAL_DIAG=$4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "start left $(left)s $(date +%T)"
python3 $M0 tlk VRNI0 soil_giveup_diag=1 soil_negpool_fix=1 n_safetynet_conserve=0 > /dev/null || exit 3
python3 $M0 tlk VRNI3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_safetynet_conserve=0 > /dev/null || exit 3
for m in 0 3; do diff <(sed "s/VRNI$m/X/g" sites2/N2_T_VRNI$m/config.js) <(sed "s/CS2I${m}N/X/g" sites2/N2_T_CS2I${m}N/config.js) > /dev/null && cmp -s sites2/N2_T_VRNI$m/spec.csv sites2/N2_T_CS2I${m}N/spec.csv && diff -rq sites2/N2_T_VRNI$m/params sites2/N2_T_CS2I${m}N/params > /dev/null && echo "VRNI$m config/spec/params same as CS2I${m}N" || { echo "VRNI$m differs from CS2I${m}N"; exit 3; }; done
A20="-p 0 -e 0 -s 20 -t 0 -n 0"; ( rs sites2/N2_T_VRNI0 "$A20" 8 "" ) & ( rs sites2/N2_T_VRNI3 "$A20" 8 "" ) & wait
: > $D/ident_vrn.txt
for m in 0 3; do echo "Toolik-prod sp20 mode $m level 0, veg_rm_n_release absent (=0): binP29VRN vs pre-change binP29CS2 (N2_T_CS2I${m}N)"; python3 $ID sites2/N2_T_VRNI$m/output sites2/N2_T_CS2I${m}N/output 2>&1 | tail -2; done | tee -a $D/ident_vrn.txt
python3 $LG --append "VEGRMN switch-off identity Toolik-prod sp20 mode 0/3 (binP29VRN vs binP29CS2)" > /dev/null; echo "left $(left)s"
bad=$(grep -o "DIFF .*" $D/ident_vrn.txt | tr " " "\n" | grep ":" | grep -vc "^run_status.nc:total_runtime$"); [ "$bad" = "0" ] || { echo "IDENTITY FAILED ($bad): stop before the pair"; exit 5; }; echo "identity ok (run_status runtime excepted)"
for a in VRN_A:0 VRN_B:1; do n=${a%:*}; v=${a#*:}
  python3 $M tlk $n soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 veg_rm_n_release=$v n_org_param_file=$T/sites2/N2_T_$n/norg/cmt_norg.txt > /dev/null || exit 3
  python3 $MP $T/sites2/N2_T_$n/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
  cmp $T/sites2/N2_T_$n/norg/cmt_norg.txt $T/sites2/N2_T_CNV_B/norg/cmt_norg.txt && echo "$n cmt_norg same as CNV_B" || exit 3
  python3 $D/mk_vrn.py $n || exit 3
done
diff -rq sites2/N2_T_VRN_A/params sites2/N2_T_CNV_B/params && diff -rq sites2/N2_T_VRN_B/params sites2/N2_T_CNV_B/params && echo "A,B params = section 48 CNV_B (cnevena 0) copy"
diff <(sed "s/VRN_A/X/g" sites2/N2_T_VRN_A/config.js) <(sed "s/CNV_B/X/g" sites2/N2_T_CNV_B/config.js); echo "(A vs CNV_B config diff above: only veg_rm_n_release expected)"
diff <(sed "s/VRN_A/X/g" sites2/N2_T_VRN_A/config.js) <(sed "s/VRN_B/X/g" sites2/N2_T_VRN_B/config.js); echo "(A vs B config diff above)"
cmp sites2/N2_T_VRN_A/restart_in/restart-eq.nc sites2/N2_T_CNV_B/restart_in/restart-eq.nc && cmp sites2/N2_T_VRN_B/restart_in/restart-eq.nc sites2/N2_T_CNV_B/restart_in/restart-eq.nc && echo "restart_in copies identical to the section 48 start"
l=$(( $(left) / 2 - 1 )); [ $l -ge 27 ] || { echo "SKIP pair (left $(left)s)"; exit 0; }
echo "pair limit $l s each, start $(date +%T)"
( rs sites2/N2_T_VRN_A "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & ( rs sites2/N2_T_VRN_B "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 ) & wait
for a in VRN_A VRN_B; do tail -2 sites2/N2_T_$a/run.log; cat out/N2_T_$a.time; done
python3 $LG --append "VEGRMN K3P2 pair sp200 cnevena-0 copy, veg_rm_n_release 0 vs 1 (binP29VRN)" > /dev/null; echo "used $(python3 $LG) $(date +%T)"; echo VRNDONE
