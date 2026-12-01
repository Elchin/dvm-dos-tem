#!/bin/bash
# §82 booked wrapper for the WIN item (analysis on existing output only): bkW.sh NAME cmd args...  -> out/N2_T_R83_N_<NAME>.time (WALL seconds)
n=$1; shift; T=/home/ejafarov/tem-dev/hg_t2; f=$T/out/N2_T_R83_N_$n.time; [ -e $f ] && { echo "time file exists $f"; exit 4; }
t0=$(date +%s.%N); "$@"; rc=$?; python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > $f; exit $rc
