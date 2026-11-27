#!/bin/bash
# CONSERVE2 (section 45): K3P2 (Toolik-prod sp200, mode 3 + NORG, same config as sections 42/44) with
# n_safetynet_conserve=2 (binP29CS2, NSBAL_DIAG=1, NSBAL_DETAIL=195-196), then level-0 switch-off identity:
# Toolik-prod sp20 modes 0 and 3, pre-port binP29VL2D vs binP29CS2 (both n_safetynet_conserve=0, new dirs),
# then Hg S sp20 mode 0 (binNXVL2D vs section 42 N2_ngi0new_S) if budget remains. Hard cap 0.02 core-h.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CS2; BO=$T/bins/binP29VL2D; BH=$T/bins/binNXVL2D
M=src/norg/mk_norg.py; M0=src/nextract2/mk_ne2.py; MP=src/norg/mkpar.py; LG=src/conserve2/ledgerCS2.py; ID=src/nextract/ident_ne.py; CAP=0.02
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && NSBAL_DIAG=$5 NSBAL_DETAIL=$6 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "start left $(left)s"
a=CS2_K3P2; python3 $M tlk $a soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_safetynet_conserve=2 n_org_param_file=$T/sites2/N2_T_$a/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$a/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
cmp $T/sites2/N2_T_$a/norg/cmt_norg.txt $T/sites2/N2_T_VL2_K3P2/norg/cmt_norg.txt && echo "cmt_norg same as VL2_K3P2"
l=$(( $(left) - 2 )); [ $l -ge 50 ] || { echo "SKIP $a (left $(left)s)"; exit 0; }
rs $BN sites2/N2_T_$a "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 195-196; tail -2 sites2/N2_T_$a/run.log
for k in NSB NSBS NSBL; do grep "^$k " sites2/N2_T_$a/run.log > dataN2/${k,,}_$a.txt; done; wc -l dataN2/ns*_$a.txt
python3 $LG --append "CONSERVE2 $a K3P2 sp200 n_safetynet_conserve=2 (binP29CS2)" > /dev/null; echo "left $(left)s"
: > dataN2/ident_cs2.txt
if [ $(left) -ge 13 ]; then
  for b in O N; do
    python3 $M0 tlk CS2I0$b soil_giveup_diag=1 soil_negpool_fix=1 n_safetynet_conserve=0 > /dev/null || exit 3
    python3 $M0 tlk CS2I3$b soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_safetynet_conserve=0 > /dev/null || exit 3
  done
  A20="-p 0 -e 0 -s 20 -t 0 -n 0"
  ( rs $BO sites2/N2_T_CS2I0O "$A20" 6 "" "" ) & ( rs $BO sites2/N2_T_CS2I3O "$A20" 6 "" "" ) & wait
  ( rs $BN sites2/N2_T_CS2I0N "$A20" 6 "" "" ) & ( rs $BN sites2/N2_T_CS2I3N "$A20" 6 "" "" ) & wait
  for m in 0 3; do echo "Toolik-prod sp20 mode $m level 0: binP29VL2D vs binP29CS2"; python3 $ID sites2/N2_T_CS2I${m}O/output sites2/N2_T_CS2I${m}N/output 2>&1 | tail -2; done | tee -a dataN2/ident_cs2.txt
  python3 $LG --append "CONSERVE2 level-0 identity Toolik-prod sp20 mode 0/3 (binP29VL2D vs binP29CS2)" > /dev/null; echo "left $(left)s"
else echo "SKIP Toolik identity (left $(left)s)" | tee -a dataN2/ident_cs2.txt; fi
if [ $(left) -ge 11 ]; then
  python3 $M0 hg cs2i0 "{\"soil_giveup_diag\": 1}" > /dev/null || exit 3
  rs $BH sites2/N2_cs2i0_S "-p 0 -e 0 -s 20 -t 0 -n 0" $(( $(left) - 1 )) "" ""
  echo "Hg S sp20 mode 0 (binNXVL2D vs section 42 N2_ngi0new_S)" | tee -a dataN2/ident_cs2.txt
  python3 $ID sites2/N2_cs2i0_S/output sites2/N2_ngi0new_S/output 2>&1 | tail -2 | tee -a dataN2/ident_cs2.txt
  python3 $LG --append "CONSERVE2 Hg S sp20 mode 0 identity (binNXVL2D)" > /dev/null
else echo "SKIP Hg identity (left $(left)s)" | tee -a dataN2/ident_cs2.txt; fi
echo "left $(left)s"; echo CS2DONE
