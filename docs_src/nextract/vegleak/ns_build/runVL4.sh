#!/bin/bash
# VEGLEAK2 (section 44): ONE K3P2 run (Toolik-prod sp200, mode 3 + NORG, same config as sections 42/43) with the per-layer
# soil N diagnostic (NSBAL_DIAG=1, NSBAL_DETAIL=195-196), then switch-off identity of the diagnostic build if budget remains.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29VL2D; BH=$T/bins/binNXVL2D; M=src/norg/mk_norg.py; M0=src/nextract2/mk_ne2.py
MP=src/norg/mkpar.py; LG=src/vegleak/ledgerVL2.py; ID=src/nextract/ident_ne.py; CAP=0.02
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && NSBAL_DIAG=$5 NSBAL_DETAIL=$6 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
a=VL2_K3P2; python3 $M tlk $a soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_org_param_file=$T/sites2/N2_T_$a/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$a/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
l=$(( $(left) - 6 )); [ $l -ge 58 ] || { echo "SKIP $a (left $(left)s)"; exit 0; }; [ $l -gt 66 ] && l=66
rs $BP sites2/N2_T_$a "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1 195-196; tail -2 sites2/N2_T_$a/run.log
for k in NSB NSBS NSBL; do grep "^$k " sites2/N2_T_$a/run.log > dataN2/${k,,}_$a.txt; done; wc -l dataN2/ns*_$a.txt
python3 $LG --append "VEGLEAK2 $a K3P2 sp200 (binP29VL2D, per-layer soil N diag)" > /dev/null; echo "left $(left)s"
if [ $(left) -ge 6 ]; then
  python3 $M0 tlk VL2I0 soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null && python3 $M0 tlk VL2I3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
  A20="-p 0 -e 0 -s 20 -t 0 -n 0"; ( rs $BP sites2/N2_T_VL2I0 "$A20" 5 "" "" ) & ( rs $BP sites2/N2_T_VL2I3 "$A20" 5 "" "" ) & wait
  for p in "T_VL2I0 T_NGI0new" "T_VL2I3 T_NGI3new"; do set -- $p; python3 $ID sites2/N2_$1/output sites2/N2_$2/output 2>&1 | tail -2; done | tee dataN2/ident_vl2.txt
fi
if [ $(left) -ge 10 ]; then
  python3 $M0 hg vl2i3 "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3}" > /dev/null || exit 3
  rs $BH sites2/N2_vl2i3_S "-p 0 -e 0 -s 20 -t 0 -n 0" $(( $(left) - 1 )) "" ""; python3 $ID sites2/N2_vl2i3_S/output sites2/N2_ngi3new_S/output 2>&1 | tail -2 | tee -a dataN2/ident_vl2.txt
else echo "SKIP Hg identity (left $(left)s)"; fi
python3 $LG --append "VEGLEAK2 identity of the diagnostic build (Toolik-prod sp20 mode 0/3 [+ Hg S sp20 mode 3])" > /dev/null; echo "left $(left)s"; echo VL2DONE
