#!/bin/bash
# VEGLEAK (section 43) run 3: switch-off identity of the committed state (diagnostic only; binP29VLD / binNXVLD,
# NSBAL_DIAG unset) vs the section-42 T1 outputs.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29VLD2; BH=$T/bins/binNXVLD; M0=src/nextract2/mk_ne2.py; LG=src/vegleak/ledgerVL.py; ID=src/nextract/ident_ne.py; CAP=0.05
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
[ $(left) -ge 35 ] || { echo "SKIP (left $(left)s)"; exit 0; }
python3 $M0 tlk VLD0 soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null && python3 $M0 tlk VLD3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
python3 $M0 hg vld0 "{\"soil_giveup_diag\": 1}" > /dev/null && python3 $M0 hg vld3 "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3}" > /dev/null || exit 3
A20="-p 0 -e 0 -s 20 -t 0 -n 0"
( rs $BP sites2/N2_T_VLD0 "$A20" 15 ) & ( rs $BP sites2/N2_T_VLD3 "$A20" 15 ) & ( rs $BH sites2/N2_vld0_S "$A20" 15 ) & ( rs $BH sites2/N2_vld3_S "$A20" 15 ) & wait
{ for p in "T_VLD0 T_NGI0new" "T_VLD3 T_NGI3new" "vld0_S ngi0new_S" "vld3_S ngi3new_S"; do set -- $p; python3 $ID sites2/N2_$1/output sites2/N2_$2/output 2>&1 | tail -2; done; } > dataN2/ident_vld.txt
cat dataN2/ident_vld.txt
python3 $LG --append "VEGLEAK identity of committed diag-only state (Toolik-prod sp20 mode 0/3, Hg S sp20 mode 0/3)" > /dev/null; echo "left $(left)s"
