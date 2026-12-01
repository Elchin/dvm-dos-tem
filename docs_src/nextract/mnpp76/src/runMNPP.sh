#!/bin/bash
# MOSSNPP (section 76): sp40 (sp stage, 40 yr) from the restart-eq copies, binM1RND (diagnostic off), 2 runs at a time, 1 core each; cap 0.05 core-h incl. compile (ledgerN76.py), pre-check.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/init/ledgerN76.py; BN=$T/bins/binM1RND; S2=$T/sites2
left() { python3 -c "print(int((0.05 - $(python3 $LG)) * 3600))"; }
run() { local nm=$1 d=$S2/N2_T_MNPP_$1 t0=$(date +%s) tf=$T/out/N2_T_MNPP_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 100 $BN -f config.js -l fatal -p 0 -e 0 -s 40 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "pre-check: 3 runs est 15 s each vs left $(left) s"; [ $(left) -ge 60 ] || { echo SKIP; exit 0; }
( run F1 ) & ( run IM ) & wait
run F1K
for nm in F1 IM F1K; do echo "$nm: $(tail -n1 $S2/N2_T_MNPP_$nm/run.log) $(cat out/N2_T_MNPP_$nm.time)"; done
python3 $LG --append "sp40 runs of F1, INITM and F1 with moss cfall(0) 0.17/12 (feather, Sphagnum), per-PFT outputs, binM1RND diag off" > /dev/null
echo "MNPP used $(python3 $LG) / 0.05 $(date +%T)"; echo RUNDONE
