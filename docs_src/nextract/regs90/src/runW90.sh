#!/bin/bash
# §90 off-vs-baseline bit-identity: 4 continuations (n = YEARS <= 75) of the §89 control from copies of its restart. I0 = binR87 (baseline, keys
# absent); I1 = binR90 keys absent; I2 = binR90 explicit defaults (fnloss factors 1.0, n_avln_perc 0, n_avln_pool 0); I3 = binR90 n_avln_perc 1 with
# avln_perc_r 0. cmp of every output file except config_record.js (records the keys) vs I0; run.log diff. Books N2_T_R90_W_*.time. usage: runW90.sh YEARS
T=/home/ejafarov/tem-dev/hg_t2; cd $T; S=$T/sites2; Y=$1; [ "$Y" -le 75 ] || { echo "n > 75"; exit 2; }
t0=$(date +%s.%N)
python3 src/init/prepW90.py I0 '{}' || exit 3
python3 src/init/prepW90.py I1 '{}' || exit 3
python3 src/init/prepW90.py I2 '{"fnloss_over_factor": 1.0, "fnloss_drain_factor": 1.0, "n_avln_perc": 0, "n_avln_pool": 0}' || exit 3
python3 src/init/prepW90.py I3 '{"n_avln_perc": 1, "avln_perc_r": 0.0}' || exit 3
bash src/init/bk90.sh W prepsites $t0 || exit 4
go() { d=$S/N2_T_R90_W_$1; bn=$2; t=$(date +%s.%N); ( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 120 $bn -f config.js -l fatal -p 0 -e $Y -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bash src/init/bk90.sh W run$1 $t; echo "$1 $(tail -n1 $d/run.log) $(cat out/N2_T_R90_W_run$1.time)"; }
go I0 $T/bins/binR87; go I1 $T/bins/binR90; go I2 $T/bins/binR90; go I3 $T/bins/binR90
t=$(date +%s.%N); a=$S/N2_T_R90_W_I0/output
for p in I1 I2 I3; do b=$S/N2_T_R90_W_$p/output; n=0; bad=0; dl=""
  for f in $(ls $a); do case $f in config_record.js) continue;; esac; n=$((n+1)); cmp -s $a/$f $b/$f || { bad=$((bad+1)); dl="$dl $f"; }; done
  echo "$p: $n output files compared with I0, $bad differ:$dl; only in $p: $(comm -13 <(ls $a) <(ls $b) | tr '\n' ' '); run.log diff lines: $(diff $S/N2_T_R90_W_I0/run.log $S/N2_T_R90_W_$p/run.log | wc -l)"
done
bash src/init/bk90.sh W cmp $t
echo "used $(python3 src/init/ledgerR90.py)"
