#!/bin/bash
# §88 item 2 (B1): ONE run. usage: runB88.sh TAG BNF FNF screen|fresh TIMEOUT BAGEQ_Y0 BAGEQ_Y1  (screen: -p 0 -e 60 TEM_EQ_FROM_RESTART=1; fresh: -p 100 -e 2000). binR85. Books prep and run separately (refuses to overwrite).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR85; tag=$1; mode=$4
t0=$(date +%s.%N); python3 src/init/prepB88.py $tag $2 $3 $mode || exit 3; bash src/init/bk88.sh B prep$tag $t0 || exit 4
d=$T/sites2/N2_T_R88_B_$tag; t=$(date +%s.%N)
if [ $mode = screen ]; then PE="-p 0 -e 60"; EV="TEM_EQ_FROM_RESTART=1"; else PE="-p 100 -e 2000"; EV="X88=1"; fi
( cd $d && env $EV BAGEQ_Y0=$6 BAGEQ_Y1=$7 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $5 $BN -f config.js -l fatal $PE -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bash src/init/bk88.sh B run$tag $t
echo "$tag $(tail -n1 $d/run.log) $(cat out/N2_T_R88_B_run$tag.time)"
