#!/bin/bash
# NORG (section 42) part 2: T4 Hg (S sp200 + C tr75 from a NEW copy of the S restart + debt sidecar). Hard cap 0.20 core-h.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BH=$T/bins/binNXNORG; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/norg/ledgerNG.py; CAP=0.20
L() { echo "- $(date -u "+%F %H:%M UTC") $* usedNG=$(python3 $LG)" >> PROGRESS.md; }
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
hgrun() { local n=$1 ag=$2 ad=$3 af=$4 kn=$5 phi=$6 rp=$7 PF=$T/sites2/N2_${1}_S/norg/cmt_norg.txt
  python3 $M hg $n "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3, \"n_org_uptake\": 1, \"n_org_param_file\": \"$PF\"}" > /dev/null || exit 3
  mkdir -p $T/sites2/N2_${n}_S/norg && python3 $MP $PF $ag $ad $af $kn 2.0 $phi $rp > /dev/null || exit 3
  local ls=$(( $(left) - 45 )); [ $ls -ge 90 ] || { echo "SKIP $n S (cap) left=$(left)"; L "NORG SKIP Hg $n S (cap)"; return 1; }
  [ $ls -gt 150 ] && ls=150; rs $BH sites2/N2_${n}_S "-p 0 -e 0 -s 200 -t 0 -n 0" $ls; tail -1 sites2/N2_${n}_S/run.log
  if [ -f sites2/N2_${n}_S/output/restart-sp.nc ] && [ ! -e sites2/N2_${n}_C/restart_in/restart-sp.nc ]; then
    cp sites2/N2_${n}_S/output/restart-sp.nc sites2/N2_${n}_C/restart_in/restart-sp.nc   # new copy
    for sc in sites2/N2_${n}_S/output/restart-sp.nc.nstarve_*; do [ -f "$sc" ] && cp -n "$sc" sites2/N2_${n}_C/restart_in/; done
    local lc=$(( $(left) - 8 )); [ $lc -gt 70 ] && lc=70
    [ $lc -ge 36 ] && rs $BH sites2/N2_${n}_C "-p 0 -e 0 -s 0 -t 75 -n 0" $lc || { echo "SKIP $n C (cap)"; L "NORG SKIP Hg $n C (cap)"; }
    tail -1 sites2/N2_${n}_C/run.log
  fi; echo "$n left $(left)s"; }
hgrun ngR 1.0 0.8 0.3 10 0.10 1
[ $(left) -ge 150 ] && hgrun ngK3 1.0 0.8 0.3 3 0.10 1 || echo "SKIP ngK3 (left $(left)s)"
python3 $LG --append "NORG part 2 (T4 Hg ngR [+ngK3] S sp200 + C tr75)" > /dev/null
L "NORG part 2 done"; echo "left $(left)s"; echo NGDONE2
