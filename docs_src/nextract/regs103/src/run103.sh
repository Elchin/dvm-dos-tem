#!/bin/bash
# §103: queue of runs, <= 4 at once, 1 core each. usage: run92.sh BIN TIMEOUT PH:TAG:YEARS ... ; continuation TEM_EQ_FROM_RESTART=1 -p 0 -e YEARS (all bageq years).
# Books N2_T_R103_<PH>_run<TAG>.time (wall of each 1-core run).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$(readlink -f $1); [ -x "$BN" ] || { echo "no binary $1"; exit 2; }; TO=$2; shift 2
go() { IFS=: read PH TAG Y <<< "$1"; d=$T/sites2/N2_T_R103_${PH}_$TAG; t=$(date +%s.%N); ( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $TO $BN -f config.js -l fatal -p 0 -e $Y -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bash src/init/bk103.sh $PH run$TAG $t; echo "$PH $TAG $(tail -n1 $d/run.log) $(cat out/N2_T_R103_${PH}_run$TAG.time) $(date +%H:%M:%S)"; }
n=0; for e in "$@"; do go $e & n=$((n+1)); if [ $n -ge 4 ]; then wait -n; n=$((n-1)); fi; done; wait
