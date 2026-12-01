#!/bin/bash
# §83 WINN: identity-off + smoke. 4 fresh sites (copies of N2_T_R81_T_BA: params, config, sp restart): A = binR81 key absent; B = binR83 key absent; C = binR83 winter_nmin 0 + winter_nimmob_mode 1; D = binR83 winter_nmin 2 (smoke only, NOT scored). tr 4 yr each. Booked W_prep, W_run_<X>. Cap guard on the WINN ledger (0.05).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG="python3 src/init/ledgerR83.py WINN"
t0=$(date +%s.%N)
python3 src/init/prepT83.py A --src N2_T_R81_T_BA --restart sp --prefix W | cut -c1-200
python3 src/init/prepT83.py B --src N2_T_R81_T_BA --restart sp --prefix W | cut -c1-200
python3 src/init/prepT83.py C --src N2_T_R81_T_BA --restart sp --prefix W --set winter_nmin=0 --set winter_nimmob_mode=1 | cut -c1-260
python3 src/init/prepT83.py D --src N2_T_R81_T_BA --restart sp --prefix W --set winter_nmin=2 | cut -c1-260
python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > out/N2_T_R83_W_prep.time
run() { local nm=$1 bn=$2 d=$T/sites2/N2_T_R83_W_$1 tf=$T/out/N2_T_R83_W_run_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  python3 -c "import sys; sys.exit(0 if 0.05 - $($LG) >= 0.004 else 1)" || { echo "SKIP $nm (cap guard, used $($LG))"; return 5; }
  local t1=$(date +%s.%N)
  ( cd $d && env BAGEQ_Y0=0 BAGEQ_Y1=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 25 $bn -f config.js -l fatal -p 0 -e 0 -s 0 -t 4 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  python3 -c "import time; print('WALL=%.2f' % (time.time()-$t1))" > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
run A $T/bins/binR81; run B $T/bins/binR83; run C $T/bins/binR83; run D $T/bins/binR83
echo "WINN used $($LG)"; echo RUNDONE_W83
