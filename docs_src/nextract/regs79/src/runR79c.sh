#!/bin/bash
# §79 item 3, B6 arms (the guard in runR79b.sh skipped them at left 0.2236 < 0.24; measured INITA rate 0.38 s/yr says pr100+eq700 = about 305 s per run = 0.169 for the pair).
# off (BA) / on (BB, nimmob_thawshare 1); config as written (thawfrac_decomp 1 in both, diag_layer_nstate 1 as in the template; output-only, restricted to eq y600-699 by DIAG_LN_Y0/Y1). Timeout 380 s per run keeps the worst case (0.211) inside the 0.50 cap.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR78; LG="python3 src/init/ledgerR79.py GATE"
python3 -c "import sys; sys.exit(0 if 0.50 - $($LG) >= 0.21 else 1)" || { echo "SKIP: cap guard"; exit 0; }
run() { local nm=$1 d=$T/sites2/N2_T_R79_$1 tf=$T/out/N2_T_R79_G_$1.time t0=$(date +%s)
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env DIAG_LN_Y0=600 DIAG_LN_Y1=699 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 380 $BN -f config.js -l fatal -p 100 -e 700 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
python3 src/init/prepR79.py BA --template DIAG_B6 --spec-from MNPP_U0 || exit 3
python3 src/init/prepR79.py BB --template DIAG_B6 --spec-from MNPP_U0 --set nimmob_thawshare=1 || exit 3
echo "B6 start $(date -u +%T)"; run BA & run BB & wait
python3 src/init/ledgerR79.py GATE --append "B6 off/on chains pr100+eq700 (BA, BB), diag_layer_nstate y600-699" > /dev/null; echo "GATE used $($LG) left $(python3 -c "print(0.50 - $($LG))")"; echo B6DONE
