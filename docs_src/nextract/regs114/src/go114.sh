#!/bin/bash
# S114 on binR110: litter C:N lever screen, CMT06 sedge+grass cnevenbr 46/47/48/52 (param COPIES), 150 yr from a copy of the CK restart, F1-F5, RI re-init at y0 (same protocol as S113; RIc/C50/C45/C40 reused from R113).
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
for v in 46 47 48 52; do CNEVENBR=$v python3 $S/prep114.py S C$v "{$T1,$F5,$RI}" b2 | cut -c1-60 || exit 1; done
diff sites2/N2_T_R113_S_RIc/params/cmt_bgcvegetation.txt sites2/N2_T_R114_S_C47/params/cmt_bgcvegetation.txt
bash $S/bk114.sh R prep $t0
bash $S/run114.sh bins/binR110 1200 S:C46:150 S:C47:150 S:C48:150 S:C52:150
grep -h ORGREINIT sites2/N2_T_R114_S_*/run.log
