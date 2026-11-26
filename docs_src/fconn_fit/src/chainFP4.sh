#!/bin/bash
# FCONN F-P4 (optional): Toolik drainage cells c00 / c02 with the pick (b 1, f_ref 0.493), sp 15 + tr 75 from NEW copies of the
# T3D stage-A restart-eq (mk_fp4.py). Cap check 0.05. Compared with T3D_<c>_C (T3K, constant f).
cd /home/ejafarov/tem-dev/hg_t2
python3 src/fconn/mk_fp4.py || exit 3
RS='rs() { local d=$1 a=$2 t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 600 $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $T/out/$(basename $d).time; }'
bash src/fconn/runFC2.sh FP4 "cap 0.05 FP4" "$RS" 'for c in c00 c02; do ( rs sites2/FC4_${c}_B "-p 0 -e 0 -s 15 -t 0 -n 0" && rs sites2/FC4_${c}_C "-p 0 -e 0 -s 0 -t 75 -n 0" ) & done; wait; L "FC4 c00 c02 done"' || exit $?
echo FP4DONE
