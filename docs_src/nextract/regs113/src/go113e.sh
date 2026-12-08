#!/bin/bash
# S113 extension: C45 (best screen arm) and RIc continued 150 yr from copies of their yr-150 restarts (F1-F5 throughout = exact chain per §111), param copies re-made by prep113 (CNEVENBR=45 for C45); re-init carried/skipped.
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
RESTART_SITE=N2_T_R113_S_C45 CNEVENBR=45 python3 $S/prep113.py E C45x "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
RESTART_SITE=N2_T_R113_S_RIc python3 $S/prep113.py E RIcx "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
cmp sites2/N2_T_R113_S_C45/params/cmt_bgcvegetation.txt sites2/N2_T_R113_E_C45x/params/cmt_bgcvegetation.txt && echo params_same_C45
bash $S/bk113.sh E prep $t0
bash $S/run113.sh bins/binR110 1200 E:C45x:150 E:RIcx:150
grep -h ORGREINIT sites2/N2_T_R113_E_*/run.log
cat out/N2_T_R113_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL", s}'
