#!/bin/bash
# launch_step_B1.sh : W0-aware feeder for wave S3B1_CMT06 (BNF-routing binary). Copy of launch_step_L5.sh logic plus a process gate:
#  start a member only if  total dvmdostem processes on the VM < 14  AND  ours < CAP,  CAP = 2 while any W0 process (args contain moss_w0/runs)
#  exists or before 17:30 UTC 2026-12-16, else CAP = 14 (the total gate still applies). After all members: ALL_DONE in jobs_S3B1_CMT06.out,
#  then finalize_step3_B1_CMT06.py --no-wait -> step3_S3B1_CMT06.txt/.json/_veg_full.txt (+ HYBRID_LOG section), FINALIZE_EXIT in jobs .out.
set -u
HY=~/tem-dev/recal_campaign/hybrid_20261213; cd $HY || exit 1
T=S3B1_CMT06; BIN=$HY/bin_S3B1/dvmdostem; OUT=$HY/jobs_$T.out; JOBS=$HY/jobs_$T.txt
[ "$(sha256sum $BIN | cut -c1-16)" = dfbbb2b30c92af66 ] || { echo "binary sha mismatch" >> $OUT; exit 1; }
while read n args; do
  [ -d runs/$n ] && [ -f runs/$n/config.js ] || { echo "missing runs/$n" >> $OUT; exit 1; }
  [ -e runs/$n/run.log ] && { echo "refuse: runs/$n/run.log exists" >> $OUT; exit 1; }
done < $JOBS
UNTIL=$(date -u -d "2026-12-16 17:30" +%s)
echo "$(date -u) feeder start pid $$ ($(wc -l < $JOBS) members)" >> $OUT
while read n args; do
  while true; do
    tot=$(ps -eo comm= | grep -c '^dvmdostem')
    ours=$(ps -eo comm=,args= | awk '$1 ~ /^dvmdostem/ && /bin_S3B1/' | wc -l)
    w0=$(ps -eo comm=,args= | awk '$1 ~ /^dvmdostem/ && /moss_w0\/runs/' | wc -l)
    if [ "$w0" -gt 0 ] || [ "$(date -u +%s)" -lt "$UNTIL" ]; then CAP=2; else CAP=14; fi
    if [ "$tot" -lt 14 ] && [ "$ours" -lt "$CAP" ]; then break; fi
    sleep 60
  done
  echo "$(date -u) start $n (tot=$tot ours=$ours w0=$w0 cap=$CAP)" >> $OUT
  ./tools/runh.sh $n $BIN $args < /dev/null >> $OUT 2>&1 &
  sleep 30
done < $JOBS
wait
echo "$(date -u) ALL_DONE" >> $OUT
python3 tools/finalize_step3_B1_CMT06.py $T --no-wait > $HY/finalize_$T.log 2>&1
echo "$(date -u) FINALIZE_EXIT=$? -> $HY/step3_$T.txt" >> $OUT
