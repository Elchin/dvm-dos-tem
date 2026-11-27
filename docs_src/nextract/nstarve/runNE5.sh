#!/bin/bash
# NX4 per-PFT veg give-up diagnostic (section 39). Step hard stop: NEXTRACT3 used <= 0.0772 (0.0672 + 0.010).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; B=$T/bins/binP29DIAG4; M=src/nextract2/mk_ne2.py; LG=src/nextract3/ledgerNE3.py; STOP=0.0772
L() { echo "- $(date -u "+%F %H:%M UTC") $* usedN3=$(python3 $LG)" >> PROGRESS.md; }
left() { python3 -c "print(int(($STOP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 a=$2 lim=$3 env=$4 t0=$(date +%s); ( cd $d && env $env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
L "NX4 diag start (binP29DIAG4 $(md5sum < $B | cut -c1-8))"
l=$(left); echo "left ${l}s"
if [ $l -ge 22 ]; then python3 $M tlk D4V3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 > /dev/null && rs sites2/N2_T_D4V3 "-p 0 -e 0 -s 200 -t 0 -n 0" $(( l < 25 ? l - 2 : 25 )) "NX4_DUMMY=1"; fi
l=$(left); echo "left ${l}s"
if [ $l -ge 8 ]; then python3 $M tlk D4V2 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 > /dev/null && rs sites2/N2_T_D4V2 "-p 0 -e 0 -s 50 -t 0 -n 0" $(( l < 10 ? l - 2 : 10 )) "NX4_NOFIX=1"; fi
python3 $LG --append "NX4 per-PFT veg give-up diagnostic (Toolik-prod D4V3 sp200, D4V2 sp50 with NX4_NOFIX)" > /dev/null
L "NX4 diag done"; echo "left $(left)s"; echo N5DONE
