#!/bin/bash
# S109 runs batch 2: 2+1 leg B1 (from A2 copy incl. .d2mcn.txt sidecar), arms R100 (respire, tgt 25), REF100 (switch off, binR109), G20 (alpha 1, tgt 20).
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
F3='"restart_thermal_memory":1,"restart_pft_frozen":1'
G='"d2m_transfer_cn":1,"d2m_transfer_cn_alpha":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RESTART_SITE=N2_T_R109_R_A2 python3 $S/prep109.py R B1 "{$T1,$F5,$G}" b2 >/dev/null || exit 1
ls sites2/N2_T_R109_R_B1/*/*d2mcn* | head -2
python3 $S/prep109.py X R100 "{$T1,$F3,\"d2m_transfer_cn\":1,\"d2m_transfer_cn_target\":25,\"d2m_transfer_cn_mode\":2}" b2 >/dev/null || exit 1
python3 $S/prep109.py X REF100 "{$T1,$F3}" b2 >/dev/null || exit 1
python3 $S/prep109.py X G20 "{$T1,$F3,\"d2m_transfer_cn\":1,\"d2m_transfer_cn_alpha\":1,\"d2m_transfer_cn_target\":20,\"d2m_transfer_cn_mode\":1}" b2 >/dev/null || exit 1
bash $S/bk109.sh R prepB $t0
bash $S/run109.sh bins/binR109 900 R:B1:1 X:R100:100 X:REF100:100 X:G20:100
t1=$(date +%s.%N); P=$S/cmp100.py; D=sites2
python3 $P $D/N2_T_R101_W_REF/output $D/N2_T_R109_W_ID10/output 0 | tail -1
python3 $P $D/N2_T_R109_R_L3/output $D/N2_T_R109_R_B1/output | tail -1
cat $D/N2_T_R109_R_A2/output/restart-eq.nc.d2mcn.txt | head -3; cmp $D/N2_T_R109_R_A2/output/restart-eq.nc.d2mcn.txt $D/N2_T_R109_R_L3/output/restart-eq.nc.d2mcn.txt && echo sidecar_same
bash $S/bk109.sh R cmp $t1
