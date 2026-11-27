#!/bin/bash
# NEXTRACT2 fix runs (section 37), hard cap = the NEXTRACT2 budget 0.25 core-h (ledgerNE2.py). <= 2 processes.
# order: prod-binary off identity (Toolik-prod sp 20 yr, new vs pre-fix binary) -> Hg Toolik v2 (sp200 + tr75)
#        -> Toolik-prod V2 -> Toolik-prod V2G2 ; every step is skipped if its estimate would exceed the cap.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29SC3; BP0=$T/bins/binP29SC2; BH=$T/bins/binNXSC3; M=src/nextract2/mk_ne2.py
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedN2=$(python3 src/nextract2/ledgerNE2.py)" >> PROGRESS.md; }
left() { python3 -c "print(int((0.25 - $(python3 src/nextract2/ledgerNE2.py)) * 3600))"; }   # seconds left
ok() { local l=$(left); [ $l -ge $1 ] || { echo "SKIP $2: needs ${1}s, ${l}s left"; L "NEXTRACT2 fix SKIP $2 (cap)"; return 1; }; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
L "NEXTRACT2 fix start (binP29SC3 $(md5sum < $BP | cut -c1-8), binNXSC3 $(md5sum < $BH | cut -c1-8))"
if ok 6 "identity"; then
  python3 $M tlk ID3new soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null && python3 $M tlk ID3old soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null || exit 3
  ( rs $BP sites2/N2_T_ID3new "-p 0 -e 0 -s 20 -t 0 -n 0" 30 ) & ( rs $BP0 sites2/N2_T_ID3old "-p 0 -e 0 -s 20 -t 0 -n 0" 30 ) & wait
  python3 src/nextract/ident_ne.py sites2/N2_T_ID3new/output sites2/N2_T_ID3old/output > dataN2/ident_ne3.txt 2>&1; tail -2 dataN2/ident_ne3.txt
fi
if ok 19 "Toolik-prod V3"; then
  python3 $M tlk V3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 > /dev/null && rs $BP sites2/N2_T_V3 "-p 0 -e 0 -s 200 -t 0 -n 0" 25
fi
if ok 112 "Hg v2"; then
  python3 $M hg v3 '{"soil_giveup_diag": 1, "n_uptake_shared_cap": 2}' > /dev/null || exit 3
  l=$(left); ls=$(( l - 40 )); [ $ls -gt 95 ] && ls=95
  rs $BH sites2/N2_v3_S "-p 0 -e 0 -s 200 -t 0 -n 0" $ls
  if [ -f sites2/N2_v3_S/output/restart-sp.nc ] && [ ! -e sites2/N2_v3_C/restart_in/restart-sp.nc ]; then
    cp sites2/N2_v3_S/output/restart-sp.nc sites2/N2_v3_C/restart_in/restart-sp.nc   # new copy
    l=$(left); lc=$(( l - 2 )); [ $lc -gt 50 ] && lc=50
    [ $lc -ge 34 ] && rs $BH sites2/N2_v3_C "-p 0 -e 0 -s 0 -t 75 -n 0" $lc || echo "SKIP Hg C (cap)"
  fi
fi
if ok 19 "Toolik-prod V3G2"; then
  python3 $M tlk V3G2 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 soil_giveup_retry=1 > /dev/null && rs $BP sites2/N2_T_V3G2 "-p 0 -e 0 -s 200 -t 0 -n 0" 25
fi
python3 src/nextract2/ledgerNE2.py --append "section 37 fix runs (diag 20-yr x3 earlier; identity Toolik-prod 20 yr new vs pre-fix; Hg Toolik v3; Toolik-prod V3/V3G2 as budget allowed)" > /dev/null
L "NEXTRACT2 fix runs done"; echo N3DONE
