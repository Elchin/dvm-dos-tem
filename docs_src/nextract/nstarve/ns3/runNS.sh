#!/bin/bash
# NSTARVE (section 40) runs: hard cap 0.12 core-h (ledgerNS.py). <= 4 processes. New case copies and new restart copies only.
# A identity (mode 0 and mode 2, new vs pre-NSTARVE binaries): Toolik-prod 20 yr, Hg Toolik sp 20 yr
# B Toolik-prod mode 3 sp200   C Hg Toolik mode 3 sp200 + tr75   D HPC/TVC 4 nfeed mode 3 (spin + main)
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29NS; BP0=$T/bins/binP29SC3; BH=$T/bins/binNXNS; BH0=$T/bins/binNXSC3
M=src/nextract2/mk_ne2.py; LG=src/nstarve/ledgerNS.py; RC=src/nstarve/run_case_ns.py; CAP=0.12
L() { echo "- $(date -u "+%F %H:%M UTC") $* usedNS=$(python3 $LG)" >> PROGRESS.md; }
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
ok() { local l=$(left); [ $l -ge $1 ] || { echo "SKIP $2: needs ${1}s, ${l}s left"; L "NSTARVE SKIP $2 (cap)"; return 1; }; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }
ID=src/nextract/ident_ne.py
L "NSTARVE start (binP29NS $(md5sum < $BP | cut -c1-8), binNXNS $(md5sum < $BH | cut -c1-8))"
# ---- A: identities (est 45 s) ----
if ok 60 "identity"; then
  for a in NSI0new NSI0old; do python3 $M tlk $a soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null || exit 3; done
  for a in NSI2new NSI2old; do python3 $M tlk $a soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=2 > /dev/null || exit 3; done
  python3 $M hg nsi0new "{\"soil_giveup_diag\": 1}" > /dev/null && python3 $M hg nsi0old "{\"soil_giveup_diag\": 1}" > /dev/null || exit 3
  python3 $M hg nsi2new "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 2}" > /dev/null && python3 $M hg nsi2old "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 2}" > /dev/null || exit 3
  A20="-p 0 -e 0 -s 20 -t 0 -n 0"
  ( rs $BP sites2/N2_T_NSI0new "$A20" 20 ) & ( rs $BP0 sites2/N2_T_NSI0old "$A20" 20 ) & ( rs $BP sites2/N2_T_NSI2new "$A20" 20 ) & ( rs $BP0 sites2/N2_T_NSI2old "$A20" 20 ) & wait
  ( rs $BH sites2/N2_nsi0new_S "$A20" 30 ) & ( rs $BH0 sites2/N2_nsi0old_S "$A20" 30 ) & ( rs $BH sites2/N2_nsi2new_S "$A20" 30 ) & ( rs $BH0 sites2/N2_nsi2old_S "$A20" 30 ) & wait
  { for p in "T_NSI0new T_NSI0old" "T_NSI2new T_NSI2old" "nsi0new_S nsi0old_S" "nsi2new_S nsi2old_S"; do set -- $p; python3 $ID sites2/N2_$1/output sites2/N2_$2/output 2>&1 | tail -2; done; } > dataN2/ident_ns.txt
  cat dataN2/ident_ns.txt
fi
# ---- B: Toolik-prod mode 3 (est 20 s) ----
if ok 26 "Toolik-prod NS3"; then
  python3 $M tlk NS3 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null && rs $BP sites2/N2_T_NS3 "-p 0 -e 0 -s 200 -t 0 -n 0" 30
fi
# ---- C: Hg Toolik mode 3 (est 110 s) ----
if ok 120 "Hg ns3"; then
  python3 $M hg ns3 "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3}" > /dev/null || exit 3
  rs $BH sites2/N2_ns3_S "-p 0 -e 0 -s 200 -t 0 -n 0" 100
  if [ -f sites2/N2_ns3_S/output/restart-sp.nc ] && [ ! -e sites2/N2_ns3_C/restart_in/restart-sp.nc ]; then
    cp sites2/N2_ns3_S/output/restart-sp.nc sites2/N2_ns3_C/restart_in/restart-sp.nc   # new copy
    for sc in sites2/N2_ns3_S/output/restart-sp.nc.nstarve_*; do [ -f "$sc" ] && cp -n "$sc" sites2/N2_ns3_C/restart_in/; done   # debt sidecar (new copy)
    l=$(left); lc=$(( l - 4 )); [ $lc -gt 50 ] && lc=50
    [ $lc -ge 36 ] && rs $BH sites2/N2_ns3_C "-p 0 -e 0 -s 0 -t 75 -n 0" $lc || { echo "SKIP Hg C (cap)"; L "NSTARVE SKIP Hg C (cap)"; }
  fi
fi
# ---- D: HPC/TVC (est 4 x 31 s, 4 parallel) ----
if ok 140 "HPC/TVC NS3"; then
  J=out/NS_jobs.txt; : > $J
  for c in HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed; do
    python3 $M prod NS3 $c soil_giveup_diag=1 n_uptake_shared_cap=3 > /dev/null || exit 3; echo "$BP $T/cs_ne2/NS3/$c $T/out/NS_NS3/$c" >> $J; done
  xargs -P 4 -L 1 python3 $RC < $J > out/NS_runs.log 2>&1
fi
python3 $LG --append "mode 3 test plan (identities mode 0/2 Toolik-prod + Hg sp20; Toolik-prod NS3 sp200; Hg ns3 sp200+tr75; HPC/TVC NS3)" > /dev/null
L "NSTARVE runs done"; echo "left $(left)s"; echo NSDONE
