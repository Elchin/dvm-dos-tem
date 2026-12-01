#!/bin/bash
# §79 item 3 gates: mode 1 off (A) vs on (B, nimmob_thawshare 1; thawfrac_decomp stays as in the template = 1 in both arms), config AS WRITTEN, binR78.
# INITA: pr100+eq1000+sp200 ; B6: pr100+eq700. spec = MNPP_U0 (layered monthly NETNMIN, TLAYER, ALD, ...). 1 core/run, 2 parallel. HARD cap 0.50 core-h (guards between stages).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR78; LG="python3 src/init/ledgerR79.py GATE"
left() { python3 -c "print(0.50 - $($LG))"; }
run() { local nm=$1 pp=$2 ee=$3 ss=$4 lim=$5 d=$T/sites2/N2_T_R79_$1 tf=$T/out/N2_T_R79_G_$1.time t0=$(date +%s)
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p $pp -e $ee -s $ss -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
python3 -c "import sys; sys.exit(0 if $(left) >= 0.30 else 1)" || { echo "SKIP INITA: cap guard"; exit 0; }
python3 src/init/prepR79.py IA --template INITA_P1 --spec-from MNPP_U0 || exit 3
python3 src/init/prepR79.py IB --template INITA_P1 --spec-from MNPP_U0 --set nimmob_thawshare=1 || exit 3
echo "INITA start $(date -u +%T)"; run IA 100 1000 200 900 & run IB 100 1000 200 900 & wait
python3 src/init/ledgerR79.py GATE --append "INITA off/on chains pr100+eq1000+sp200 (IA, IB)" > /dev/null; echo "GATE used $($LG) left $(left)"
python3 -c "import sys; sys.exit(0 if $(left) >= 0.24 else 1)" || { echo "SKIP B6: cap guard (left $(left) < 0.24)"; echo GATEDONE; exit 0; }
python3 src/init/prepR79.py BA --template DIAG_B6 --spec-from MNPP_U0 || exit 3
python3 src/init/prepR79.py BB --template DIAG_B6 --spec-from MNPP_U0 --set nimmob_thawshare=1 || exit 3
echo "B6 start $(date -u +%T)"; run BA 100 700 0 650 & run BB 100 700 0 650 & wait
python3 src/init/ledgerR79.py GATE --append "B6 off/on chains pr100+eq700 (BA, BB)" > /dev/null; echo "GATE used $($LG) left $(left)"; echo GATEDONE
