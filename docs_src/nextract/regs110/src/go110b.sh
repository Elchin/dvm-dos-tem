#!/bin/bash
# S110: re-init relaxation points RI25 / RI50 (same config as RI, 25 / 50 yr), then scoring an110.py.
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
X='{"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3,"restart_thermal_memory":1,"restart_pft_frozen":1,"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55}'
for t in RI25 RI50; do python3 $S/prep110.py X $t "$X" b2 >/dev/null || exit 1; done; bash $S/bk110.sh X prepC $t0
bash $S/run110.sh bins/binR110 300 X:RI25:25 X:RI50:50
t1=$(date +%s.%N); source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; python3 $S/an110.py 2>&1 | tail -12; bash $S/bk110.sh R score $t1
cat out/N2_T_R110_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL", s}'
