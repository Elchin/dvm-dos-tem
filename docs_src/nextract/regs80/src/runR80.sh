#!/bin/bash
# §80 item 1 BAGEQ runs: sp40 from the end-of-eq restart (copy) of the six §78/§79 arms (F1 FA/FB, INITA IA/IB, B6 BA/BB; A = mode 1 off, B = nimmob_thawshare 1; thawfrac_decomp 1 in all), config as written.
# N = binR80 with bageq_diag 1 ; C = control, binR78 (old build), same restart and config without the key; 0 = binR80 with the key absent (FA, BA only).
# 1 core per run, 2 parallel, timeout 45 s per run, HARD cap 0.15 core-h (guard before each pair, includes compile, unit tests, analysis already booked).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN80=$T/bins/binR80; BN78=$T/bins/binR78; LG="python3 src/init/ledgerR80.py BAG"
declare -A SRC=( [FA]=N2_T_R78_FA [FB]=N2_T_R78_FB [IA]=N2_T_R79_IA [IB]=N2_T_R79_IB [BA]=N2_T_R79_BA [BB]=N2_T_R79_BB )
run() { local nm=$1 bn=$2 d=$T/sites2/N2_T_R80_$1 tf=$T/out/N2_T_R80_B_$1.time t0=$(date +%s)
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env DIAG_LN_SP=1 DIAG_LN_Y0=20 DIAG_LN_Y1=39 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 45 $bn -f config.js -l fatal -p 0 -e 0 -s 40 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
guard() { python3 -c "import sys; sys.exit(0 if 0.15 - $($LG) >= $1 else 1)"; }
for arm in ${ARMS:-FA FB IA IB BA BB}; do
  guard 0.03 || { echo "SKIP $arm: cap guard (used $($LG))"; continue; }
  python3 src/init/prepR80.py ${arm}N --src ${SRC[$arm]} --set bageq_diag=1 || exit 3
  python3 src/init/prepR80.py ${arm}C --src ${SRC[$arm]} || exit 3
  run ${arm}N $BN80 & run ${arm}C $BN78 & wait; echo "BAG used $($LG)"
done
for arm in ${ARMS0:-FA BA}; do :; done
guard 0.02 && { python3 src/init/prepR80.py FA0 --src ${SRC[FA]} && python3 src/init/prepR80.py BA0 --src ${SRC[BA]} && { run FA0 $BN80 & run BA0 $BN80 & wait; echo "BAG used $($LG)"; }; }
python3 src/init/ledgerR80.py BAG --append "BAGEQ runs: sp40 from end-of-eq restart copies of FA FB IA IB BA BB, binR80 bageq_diag 1 (N) vs binR78 control (C), plus binR80 key-absent FA0 BA0" > /dev/null; echo RUNDONE
