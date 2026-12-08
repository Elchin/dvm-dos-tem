#!/bin/bash
# §133: ONE continuation arm. usage: run133.sh TAG YEARS. binR110 (the binary of the RI chain), TEM_EQ_FROM_RESTART=1, -p 0 -e YEARS, 1 core. Books out/N2_T_R133_run<TAG>.time (refuses to overwrite).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$(readlink -f $T/bins/binR110); tag=$1; Y=$2; tf=$T/out/N2_T_R133_run$tag.time
[ -e $tf ] && { echo "time file exists $tf"; exit 4; }
d=$T/sites2/N2_T_R133_$tag; [ -d $d ] || { echo "no site $d"; exit 3; }
t0=$(date +%s.%N)
( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 900 $BN -f config.js -l fatal -p 0 -e $Y -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
python3 -c "import time,sys; print('WALL=%.2f' % (time.time()-float(sys.argv[1])))" $t0 > $tf
echo "$tag $(tail -n1 $d/run.log) $(cat $tf)"
