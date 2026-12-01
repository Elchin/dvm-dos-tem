#!/bin/bash
# §91: run prepared sites in parallel (<= 4 at once), 1 core each. usage: run91.sh PH YEARS BIN TIMEOUT TAG... ; continuation TEM_EQ_FROM_RESTART=1 -p 0 -e YEARS,
# BAGEQ for all years. Books N2_T_R91_<PH>_run<TAG>.time (wall of each 1-core run).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; PH=$1; Y=$2; BN=$3; TO=$4; shift 4
go() { d=$T/sites2/N2_T_R91_${PH}_$1; t=$(date +%s.%N); ( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $TO $BN -f config.js -l fatal -p 0 -e $Y -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bash src/init/bk91.sh $PH run$1 $t; echo "$1 $(tail -n1 $d/run.log) $(cat out/N2_T_R91_${PH}_run$1.time)"; }
n=0; for tag in "$@"; do go $tag & n=$((n+1)); if [ $n -ge 4 ]; then wait -n; n=$((n-1)); fi; done; wait
