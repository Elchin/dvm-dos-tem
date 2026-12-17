#!/bin/bash
# 2026-12-16 item 4: T3K re-score with the late TVC state from the continuation chain c3 (latest finished 20-yr segment).
# usage: tvc_late.sh NAME  -> caseset copy cs/sites_NAME (sites_d4sci + TVC restart0 = c3 segment restart; old kept as restart0_d4sci.nc)
set -eu; N=$1; P=/home/ejafarov/tem-dev/hg_on_prod
R=$P/respin/TVC_Warming_nfeed_c3; SEG=$(ls -d $R/seg*/output/restart-sc.nc | sort | tail -2 | head -1)
CS=$P/cs/sites_$N; [ ! -e $CS ] || { echo exists; exit 1; }; cp -a $P/cs/sites_d4sci $CS
mv $CS/TVC_Warming_nfeed/restart0.nc $CS/TVC_Warming_nfeed/restart0_d4sci.nc; cp $SEG $CS/TVC_Warming_nfeed/restart0.nc; echo "TVC restart from $SEG" | tee $CS/TVC_restart_source.txt
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
cd /home/ejafarov/tem-dev/hg_t2; K=$(cat $P/src/T3K.ms); SCI=$(cat $P/src/SCI_tvchpc.json); export K SCI SRC_CS=$CS
bash $P/src/runHP.sh $N 'var '$N' "$K" --sci "$SCI" --scitk' > $P/logs/var_$N.log 2>&1
python3 src/reem/scoreR.py $N > $P/logs/score9_$N.txt 2>&1; python3 src/doc2/crit_mehg.py $N > $P/logs/mehg7_$N.txt 2>&1
echo TVCLDONE $N
