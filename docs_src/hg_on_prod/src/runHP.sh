#!/bin/bash
# HG_ON_PROD runs (copy of hg_t2/src/t3/runT3.sh without the T3 core-h ledger; binary bins/binHP = feat/hg-on-prod d72bf3c4 build).
# <= 4 processes. usage: runHP.sh LABEL 'cmd1' 'cmd2' ...
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
T=/home/ejafarov/tem-dev/hg_t2; P=/home/ejafarov/tem-dev/hg_on_prod; cd $T; mkdir -p an2/s2 an2/r out
B=${BINP:-$P/bins/binHP}
D=$T/wt/config/hg_deposition_toolik_obrist2017.csv
export DEP_TVC=$T/wt/config/hg_deposition_tvc_geoschem.csv DEP_HPC=$T/wt/config/hg_deposition_hpc_geoschem.csv
export SRC_CS=${SRC_CS:-$T/cs/sites_d4}
L() { echo "- $(date '+%F %H:%M %Z') $*" >> $P/PROGRESS.md; }
PS='"hg_spinup": 1, "hg_mehg": 1, "hg_t2": 1, "hg_t2_mehg_preset": 1'
mk() { local N=$1 X=$2; shift 2; [ -d cs2/$N ] && { echo "exists $N"; exit 3; }
  python3 $P/src/mk_hp.py $N "{\"hg_dep_file\": \"$D\", $PS${X:+, $X}}" "$@" > $P/logs/mk_$N.log 2>&1 || { echo "mk fail $N"; exit 3; }; }
cs() { python3 wt/tests/regression/run_case.py $B cs2/$1/$2 out/${1}_$2 > out/${1}_$2.log 2>&1; }
tk() { local N=$1 k=$2 t0=$(date +%s)
  (cd sites2/${N}_${k}_sp && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $B -f config.js -l fatal -p 0 -e 0 -s 15 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
  (cd sites2/${N}_${k}_tr && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $B -f config.js -l fatal -p 0 -e 0 -s 0 -t 75 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
  echo "WALL=$(( $(date +%s) - t0 ))" > out/${N}_tlk_${k}.time; }
tkP() { local N=$1 k=$2 t0=$(date +%s)
  (cd sites2/${N}_${k}_A && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $B -f config.js -l fatal -p 10 -e 50 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
  tk $N $k; echo "WALL=$(( $(date +%s) - t0 ))" > out/${N}_tlk_${k}.time; }
an() { local N=$1; bash src/an2.sh $N > an2/sum_$N.txt 2>&1; python3 src/m2/an_m2.py $N > an2/s2/$N.json 2> an2/s2/$N.err
  python3 src/doc/an_doc.py $N > an2/r/doc_$N.json 2> an2/r/doc_$N.err; }
var() { local N=$1 X=$2; shift 2; mk $N "$X" "$@"
  if [[ " $* " == *" --prodtoolik "* ]]; then cs $N TVC_Warming_nfeed & cs $N HPC_Warming_nfeed & tkP $N proxy & tkP $N ch4 & wait
  else cs $N TVC_Warming_nfeed & cs $N HPC_Warming_nfeed & tk $N proxy & tk $N ch4 & wait; fi
  an $N; L "run $N done (bin $(md5sum $B | cut -c1-8))"; }
LBL=$1; shift; L "HP chain $LBL start (bin $(md5sum $B | cut -c1-8))"
for x in "$@"; do eval "$x"; done
L "HP chain $LBL done"; echo HPDONE $LBL
