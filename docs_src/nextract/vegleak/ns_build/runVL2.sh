#!/bin/bash
# VEGLEAK (section 43) run 2: switch-off identity (binP29VL / binNXVL vs the section-42 T1 outputs of the pre-fix
# binaries), NORG-on-without-block identity at Toolik (HPC/TVC situation), then K3P2 with the fix (+ NSB diag).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29VL; BH=$T/bins/binNXVL; M0=src/nextract2/mk_ne2.py; M=src/norg/mk_norg.py
MP=src/norg/mkpar.py; LG=src/vegleak/ledgerVL.py; ID=src/nextract/ident_ne.py; CAP=0.05
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && NSBAL_DIAG=$5 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
[ $(left) -ge 100 ] || { echo "SKIP all (left $(left)s)"; exit 0; }
python3 $M0 tlk VLI0 soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null && python3 $M0 tlk VLI3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
python3 $M0 hg vli0 "{\"soil_giveup_diag\": 1}" > /dev/null && python3 $M0 hg vli3 "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3}" > /dev/null || exit 3
python3 $M tlk VLNB soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_org_param_file=$T/sites2/N2_T_VLNB/norg/cmt_norg.txt > /dev/null || exit 3
sed "s#^// CMT06 #// CMT96 #" src/norg/params/cmt_norg.txt > sites2/N2_T_VLNB/norg/cmt_norg.txt   # no CMT06 block (as HPC CMT01 / TVC CMT51)
A20="-p 0 -e 0 -s 20 -t 0 -n 0"
( rs $BP sites2/N2_T_VLI0 "$A20" 30 "" ) & ( rs $BP sites2/N2_T_VLI3 "$A20" 30 "" ) & ( rs $BH sites2/N2_vli0_S "$A20" 30 "" ) & ( rs $BH sites2/N2_vli3_S "$A20" 30 "" ) & wait
rs $BP sites2/N2_T_VLNB "$A20" 30 ""
{ for p in "T_VLI0 T_NGI0new" "T_VLI3 T_NGI3new" "vli0_S ngi0new_S" "vli3_S ngi3new_S" "T_VLNB T_NGI3new"; do set -- $p; python3 $ID sites2/N2_$1/output sites2/N2_$2/output 2>&1 | tail -2; done; } > dataN2/ident_vl.txt
cat dataN2/ident_vl.txt; grep -h "NORG:" sites2/N2_T_VLNB/run.log
python3 $LG --append "VEGLEAK identity (Toolik-prod sp20 mode 0/3, Hg S sp20 mode 0/3, Toolik NORG-on no block)" > /dev/null
a=VL_K3P2f; python3 $M tlk $a soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1 n_org_param_file=$T/sites2/N2_T_$a/norg/cmt_norg.txt > /dev/null || exit 3
python3 $MP $T/sites2/N2_T_$a/norg/cmt_norg.txt 1.0 0.8 0.3 3 2.0 0.20 1 > /dev/null || exit 3
l=$(( $(left) - 5 )); [ $l -ge 60 ] || { echo "SKIP $a (left $(left)s)"; exit 0; }; [ $l -gt 75 ] && l=75
rs $BP sites2/N2_T_$a "-p 0 -e 0 -s 200 -t 0 -n 0" $l 1; tail -2 sites2/N2_T_$a/run.log; grep "^NSB " sites2/N2_T_$a/run.log > dataN2/nsb_$a.txt
grep -h "VEGLEAK\|summary" sites2/N2_T_$a/run.log
python3 $LG --append "VEGLEAK $a K3P2 sp200 (binP29VL, fix on, NSB diag)" > /dev/null; echo "left $(left)s"; echo VLDONE2
