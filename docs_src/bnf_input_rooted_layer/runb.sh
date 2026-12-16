#!/bin/bash
# runb.sh NAME BIN ARGS... : one run, 1 core (copy of hybrid tools/runh.sh, runs dir ~/tem-dev/bnf_layer/runs)
N=$1; B=$2; shift 2; D=~/tem-dev/bnf_layer/runs/$N
cd $D || exit 1
env -i PATH=/usr/bin:/bin HOME=/tmp LANG=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib \
  /usr/bin/time -f "$N %e s wall" -o wall.time $B "$@" -f config.js -l disabled --no-output-cleanup < /dev/null > run.log 2>&1
echo "EXIT_CODE=$?" >> run.log; echo "$(date) $N $(tail -1 run.log)"
