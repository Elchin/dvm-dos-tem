#!/bin/bash
# §120: queue of sc-stage runs, <= 4 at once, 1 core each. usage: run120.sh BIN TIMEOUT PH:TAG:YEARS ... ; -p 0 -e 0 -s 0 -t 0 -n YEARS (the S21H spin protocol, sc stage). Books N2_T_R120_<PH>_run<TAG>.time.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$(readlink -f $1); [ -x "$BN" ] || { echo "no binary $1"; exit 2; }; TO=$2; shift 2
go() { IFS=: read PH TAG Y <<< "$1"; d=$T/sites2/N2_T_R120_${PH}_$TAG; t=$(date +%s.%N); ( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $TO $BN -f config.js -l fatal -p 0 -e 0 -s 0 -t 0 -n $Y --no-output-cleanup > run.log 2>&1; echo EXIT=$? >> run.log )
  # scorer compat: *_sc.nc visible as *_eq.nc (symlinks inside this site's own output dir)
  [ -e $d/output/restart-sc.nc ] && ln -s restart-sc.nc $d/output/restart-eq.nc   # scorer compat (an116 reads restart-eq.nc)
  for f in $d/output/*_sc.nc; do [ -e "$f" ] && ln -s $(basename $f) ${f%_sc.nc}_eq.nc; done
  python3 -c "import time,sys; print('WALL=%.2f' % (time.time()-float(sys.argv[1])))" $t > $T/out/N2_T_R120_${PH}_run$TAG.time; }
n=0; for e in "$@"; do go $e & n=$((n+1)); if [ $n -ge 4 ]; then wait -n; n=$((n-1)); fi; done; wait
