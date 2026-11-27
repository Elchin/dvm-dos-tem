#!/bin/bash
# CONSERVE2 (section 45) extra: level-1 switch-off identity of binP29CS2 vs section 42 references (Toolik-prod sp20
# modes 0/3; configs carry n_safetynet_conserve=1 from NL_P01_S), exercising the "== 1" -> ">= 1" edits. Gated on budget.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CS2; M0=src/nextract2/mk_ne2.py; LG=src/conserve2/ledgerCS2.py; ID=src/nextract/ident_ne.py; CAP=0.02
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "start left $(left)s"; [ $(left) -ge 16 ] || { echo "SKIP level-1 identity" | tee -a dataN2/ident_cs2.txt; exit 0; }
python3 $M0 tlk CS2I0L1 soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null && python3 $M0 tlk CS2I3L1 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
A20="-p 0 -e 0 -s 20 -t 0 -n 0"; ( rs $BN sites2/N2_T_CS2I0L1 "$A20" 6 ) & ( rs $BN sites2/N2_T_CS2I3L1 "$A20" 6 ) & wait
for p in "T_CS2I0L1 T_NGI0new 0" "T_CS2I3L1 T_NGI3new 3"; do set -- $p; echo "Toolik-prod sp20 mode $3 level 1: binP29CS2 vs section 42 N2_$2"; python3 $ID sites2/N2_$1/output sites2/N2_$2/output 2>&1 | tail -2; done | tee -a dataN2/ident_cs2.txt
python3 $LG --append "CONSERVE2 level-1 identity Toolik-prod sp20 mode 0/3 (binP29CS2 vs s42)" > /dev/null; echo "left $(left)s"; echo CS2bDONE
