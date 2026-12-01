#!/bin/bash
# §88 item 1 (A0): ONE continuation run. usage: runA88.sh TAG SOL YEARS TIMEOUT [BAGEQ_Y0 BAGEQ_Y1]. binR85 (= §86 item 3 binary), TEM_EQ_FROM_RESTART=1, -p 0 -e YEARS. Books prep (a) and run (r) separately; refuses to overwrite times.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR85; tag=$1
t0=$(date +%s.%N); python3 src/init/prepA88.py $tag $2 || exit 3; bash src/init/bk88.sh A prep$tag $t0 || exit 4
d=$T/sites2/N2_T_R88_A_$tag; t=$(date +%s.%N); EV=""; [ -n "$5" ] && EV="BAGEQ_Y0=$5 BAGEQ_Y1=$6"
( cd $d && env $EV TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $4 $BN -f config.js -l fatal -p 0 -e $3 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bash src/init/bk88.sh A run$tag $t
echo "$tag $(tail -n1 $d/run.log) $(cat out/N2_T_R88_A_run$tag.time) used $(python3 src/init/ledgerR88.py A0)"
