#!/bin/bash
# §80 item 1 BAGEQ runs, second pass with the corrected binary binR80b (the first pass binR80 had the flag reset bug: bageq_diag 1 never took effect, so its outputs only serve as extra off-state data).
# M = binR80b, bageq_diag 1, sp40 from the end-of-eq restart copy of each arm; FA0b, BA0b = binR80b key absent. 2 parallel, timeout 45 s per run, HARD cap 0.15 core-h (guard before each pair).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR80b; LG="python3 src/init/ledgerR80.py BAG"
declare -A SRC=( [FA]=N2_T_R78_FA [FB]=N2_T_R78_FB [IA]=N2_T_R79_IA [IB]=N2_T_R79_IB [BA]=N2_T_R79_BA [BB]=N2_T_R79_BB )
run() { local nm=$1 d=$T/sites2/N2_T_R80_$1 tf=$T/out/N2_T_R80_B_$1.time t0=$(date +%s)
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env DIAG_LN_SP=1 DIAG_LN_Y0=20 DIAG_LN_Y1=39 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 45 $BN -f config.js -l fatal -p 0 -e 0 -s 40 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf) csv=$(ls $d/output/bageq_layer.csv 2>/dev/null | wc -l)"; }
guard() { python3 -c "import sys; sys.exit(0 if 0.15 - $($LG) >= $1 else 1)"; }
for pair in "FA FB" "IA IB" "BA BB"; do
  set -- $pair; guard 0.025 || { echo "SKIP $pair: cap guard (used $($LG))"; continue; }
  for arm in $pair; do python3 src/init/prepR80.py ${arm}M --src ${SRC[$arm]} --set bageq_diag=1 > /dev/null || exit 3; done
  run ${1}M & run ${2}M & wait; echo "BAG used $($LG)"
done
guard 0.02 && { python3 src/init/prepR80.py FA0b --src ${SRC[FA]} > /dev/null && python3 src/init/prepR80.py BA0b --src ${SRC[BA]} > /dev/null && { run FA0b & run BA0b & wait; echo "BAG used $($LG)"; }; }
python3 src/init/ledgerR80.py BAG --append "BAGEQ runs pass 2 (binR80b, flag fix): sp40 from end-of-eq restart copies FAM FBM IAM IBM BAM BBM (bageq_diag 1), FA0b BA0b (key absent); pass 1 (binR80: N, C controls on binR78, FA0 BA0) booked earlier" > /dev/null; echo RUNDONE
