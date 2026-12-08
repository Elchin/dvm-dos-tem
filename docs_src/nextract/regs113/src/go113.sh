#!/bin/bash
# S113 on binR110: litter C:N lever screen. RI (control) + CMT06 sedge/grass cnevenbr 50/45/40 (param COPIES), 150 yr each from a copy of the CK restart, F1-F5, RI re-init applied at start.
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
python3 $S/prep113.py S RIc "{$T1,$F5,$RI}" b2 >/dev/null || exit 1
for v in 50 45 40; do CNEVENBR=$v python3 $S/prep113.py S C$v "{$T1,$F5,$RI}" b2 | cut -c1-60 || exit 1; done
python3 -c "import json; print(json.load(open('sites2/N2_T_R113_S_C45/r113_record.json'))['cnevenbr_edit'])"
diff sites2/N2_T_R113_S_RIc/params/cmt_bgcvegetation.txt sites2/N2_T_R113_S_C45/params/cmt_bgcvegetation.txt
bash $S/bk113.sh R prep $t0
bash $S/run113.sh bins/binR110 1200 S:RIc:150 S:C50:150 S:C45:150 S:C40:150
grep -h ORGREINIT sites2/N2_T_R113_S_*/run.log
