#!/bin/bash
# §81 item 3 TRBAG: transient bag-equivalent runs, binR80b, bageq_diag 1, tr 106 yr (1901-2006) from the sp restart copy (F1, INITA) or sp200+tr106 from the eq restart copy (B6). csv years limited to stage years 84-105 (1985-2006).
# 2 runs in parallel, per-run timeout, cap guard on the TRB ledger (HARD cap 0.10 core-h incl. analysis; reserve 0.006 for analysis). B6 pair only if it fits.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR80b; LG="python3 src/init/ledgerR81.py TRB"
run() { local nm=$1 args=$2 to=$3 d=$T/sites2/N2_T_R81_T_$1 tf=$T/out/N2_T_R81_T_run_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  local t0=$(date +%s.%N)
  ( cd $d && env BAGEQ_Y0=84 BAGEQ_Y1=105 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $to $BN -f config.js -l fatal $args > run.log 2>&1; echo EXIT=$? >> run.log )
  python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf) csv_lines=$(wc -l < $d/output/bageq_layer.csv 2>/dev/null)"; }
for pair in "FA FB" "IA IB"; do set -- $pair
  python3 -c "import sys; sys.exit(0 if 0.10 - $($LG) >= 0.014 else 1)" || { echo "SKIP $pair (cap guard, used $($LG))"; continue; }
  run $1 "-p 0 -e 0 -s 0 -t 106 -n 0" 80 & run $2 "-p 0 -e 0 -s 0 -t 106 -n 0" 80 & wait; echo "TRB used $($LG)"
done
W=$(cat out/N2_T_R81_T_run_FA.time out/N2_T_R81_T_run_FB.time out/N2_T_R81_T_run_IA.time out/N2_T_R81_T_run_IB.time 2>/dev/null | sed "s/WALL=//" | sort -n | tail -1)
python3 -c "import sys; sys.exit(0 if 0.10 - $($LG) - 0.006 >= 2*($W+58)/3600 else 1)" && { run BA "-p 0 -e 0 -s 200 -t 106 -n 0" 190 & run BB "-p 0 -e 0 -s 200 -t 106 -n 0" 190 & wait; echo "TRB used $($LG)"; } || echo "SKIP B6 pair (cap guard: used $($LG), longest tr wall $W s)"
echo RUNDONE
