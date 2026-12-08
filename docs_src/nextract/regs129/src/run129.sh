#!/bin/bash
# §129: ONE diagnostic arm. usage: run129.sh TAG [prep129 args...]. binR78 (the as-written union build that made R78_FA), fresh pr100 + eq100, 1 core. Books WALL into out/N2_T_R129_<TAG>.time (refuses to overwrite).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR78; tag=$1; shift; tf=$T/out/N2_T_R129_$tag.time
[ -e $tf ] && { echo "time file exists $tf"; exit 4; }
python3 src/init/prep129.py $tag "$@" || exit 3
d=$T/sites2/N2_T_R129_$tag; t0=$(date +%s.%N)
( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 400 $BN -f config.js -l fatal -p 100 -e 100 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
python3 -c "import time,sys; print('WALL=%.2f' % (time.time()-float(sys.argv[1])))" $t0 > $tf
echo "$tag $(tail -n1 $d/run.log) $(cat $tf)"
