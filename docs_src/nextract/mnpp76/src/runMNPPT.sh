#!/bin/bash
# MOSSNPP (section 76) thermal-sensitivity runs: sp40 of T0, T2D, T22 (binM1RND), 2 at a time, 1 core each; same cap/ledger as runMNPP.sh.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/init/ledgerN76.py; BN=$T/bins/binM1RND; S2=$T/sites2
left() { python3 -c "print(int((0.05 - $(python3 $LG)) * 3600))"; }
run() { local nm=$1 d=$S2/N2_T_MNPP_$1 t0=$(date +%s) tf=$T/out/N2_T_MNPP_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 100 $BN -f config.js -l fatal -p 0 -e 0 -s 40 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "pre-check: 3 runs est 12 s each vs left $(left) s"; [ $(left) -ge 60 ] || { echo SKIP; exit 0; }
( run T0 ) & ( run T2D ) & wait
run T22
for nm in T0 T2D T22; do echo "$nm: $(tail -n1 $S2/N2_T_MNPP_$nm/run.log) $(cat out/N2_T_MNPP_$nm.time)"; done
python3 $LG --append "sp40 thermal-sensitivity runs: moss_dyn 0 (1 cm), moss_dyn 2 default (about 0.15 cm), moss_dyn 2 fixed 2 cm, from the F1 restart-eq, binM1RND" > /dev/null
echo "MNPP used $(python3 $LG) / 0.05 $(date +%T)"; echo RUNTDONE
