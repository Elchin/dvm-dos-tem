#!/bin/bash
# 2026-12-16 follow-up item 3: one HPC candidate. usage: hpc_cand.sh NAME 'JSON edits'
#  1) caseset copy with the edits (mkcs_hpc.py); 2) HPC re-spin 100 yr (5 x 20-yr sc segments, Hg off, science switches) from the
#  d4sci HPC state with the edited parameters (d4sci_spin2.py, CS override); 3) the re-spun restart becomes the copy's HPC restart0;
#  4) full T3K set (runHP.sh var NAME, re-spun TVC + candidate HPC + k2 Toolik with the science switches = HPX protocol) + scoreR / crit_mehg.
set -eu; N=$1; P=/home/ejafarov/tem-dev/hg_on_prod; S=$P/wt/docs_src/hg_on_prod/src
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
python3 $S/mkcs_hpc.py $N "$2"
CS=$P/cs/sites_hpc_$N; export CS START=$CS/HPC_Warming_nfeed/restart0.nc Y0=200 TAG=$N SEGY=20
python3 $S/d4sci_spin2.py $P/bins/binHP HPC_Warming_nfeed 5 5 0.001 > $P/logs/hpcspin_$N.log 2>&1
mv $CS/HPC_Warming_nfeed/restart0.nc $CS/HPC_Warming_nfeed/restart0_d4sci.nc; cp $P/respin/HPC_Warming_nfeed_$N/seg005/output/restart-sc.nc $CS/HPC_Warming_nfeed/restart0.nc
cd /home/ejafarov/tem-dev/hg_t2; K=$(cat $P/src/T3K.ms); SCI=$(cat $P/src/SCI_tvchpc.json); export K SCI SRC_CS=$CS
bash $P/src/runHP.sh $N 'var '$N' "$K" --sci "$SCI" --scitk' > $P/logs/var_$N.log 2>&1
python3 src/reem/scoreR.py $N > $P/logs/score9_$N.txt 2>&1; python3 src/doc2/crit_mehg.py $N > $P/logs/mehg7_$N.txt 2>&1
echo CANDDONE $N
