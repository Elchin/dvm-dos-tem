#!/bin/bash
# S110 runs: ID10 off identity (G3T copy); 2+1 L3/A2 -> B1 with F1-F5 + R t25 + re-init; arms R20 (R t20) and RI (R t25 + re-init 55), 100 yr from CK copy.
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
F3='"restart_thermal_memory":1,"restart_pft_frozen":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
R='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2'
RI='"org_reinit_cn":1,"org_reinit_cn_target":55'
RESTART_SITE=N2_T_R98_G_G3T python3 $S/prep110.py W ID10 '{"nleach_split_out":1,"d2m_transfer_gate":3,"restart_thermal_memory":0,"restart_pft_frozen":0,"restart_bgc_queue":0,"restart_growingttime":0,"restart_debug_log":0,"d2m_transfer_cn":0,"d2m_transfer_cn_mode":0,"org_reinit_cn":0}' b2 >/dev/null || exit 1
for x in L3 A2; do python3 $S/prep110.py R $x "{$T1,$F5,$R,$RI}" b2 >/dev/null || exit 1; done
python3 $S/prep110.py X R20 "{$T1,$F3,\"d2m_transfer_cn\":1,\"d2m_transfer_cn_target\":20,\"d2m_transfer_cn_mode\":2}" b2 >/dev/null || exit 1
python3 $S/prep110.py X RI "{$T1,$F3,$R,$RI}" b2 >/dev/null || exit 1
bash $S/bk110.sh R prepA $t0
bash $S/run110.sh bins/binR110 900 X:R20:100 X:RI:100 W:ID10:10 R:L3:3 R:A2:2
t1=$(date +%s.%N); RESTART_SITE=N2_T_R110_R_A2 python3 $S/prep110.py R B1 "{$T1,$F5,$R,$RI}" b2 >/dev/null || exit 1; bash $S/bk110.sh R prepB $t1
bash $S/run110.sh bins/binR110 300 R:B1:1
t2=$(date +%s.%N); D=sites2; P=$S/cmp100.py
python3 $P $D/N2_T_R101_W_REF/output $D/N2_T_R110_W_ID10/output 0 | tail -1 | cut -c1-40
python3 $P $D/N2_T_R110_R_L3/output $D/N2_T_R110_R_B1/output | tail -1 | cut -c1-40; python3 $P $D/N2_T_R110_R_L3/output $D/N2_T_R110_R_B1/output | grep -o "DIFF.*" | cut -c1-200
grep -h ORGREINIT $D/N2_T_R110_R_L3/run.log $D/N2_T_R110_R_B1/run.log $D/N2_T_R110_X_RI/run.log; head -1 $D/N2_T_R110_X_RI/output/restart-eq.nc.orgreinit.txt
bash $S/bk110.sh R cmp $t2
