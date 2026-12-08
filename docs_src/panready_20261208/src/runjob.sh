#!/bin/bash
# runjob.sh NAME BIN RUNDIR ARGS... : one run, 1 core, timed (booking in time/NAME.time)
N=$1; B=$2; D=$3; shift 3; P=~/tem-dev/panarctic_ready
cd $D || exit 1
env -i PATH=/usr/bin:/bin HOME=/tmp LANG=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib \
  /usr/bin/time -f "$N %e s wall %U user %S sys" -o $P/time/$N.time $B "$@" -f config.js -l disabled --no-output-cleanup < /dev/null > run.log 2>&1
echo "EXIT_CODE=$?" >> run.log; echo "$N $(tail -1 run.log)"
