#!/bin/bash
# S109 runs batch 1: off identity ID10 (from G3T copy), 2+1 legs L3/A2 (G mode + F1-F5), arm G100 (alpha 1, tgt 25).
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
F3='"restart_thermal_memory":1,"restart_pft_frozen":1'
G='"d2m_transfer_cn":1,"d2m_transfer_cn_alpha":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RESTART_SITE=N2_T_R98_G_G3T python3 $S/prep109.py W ID10 '{"nleach_split_out":1,"d2m_transfer_gate":3,"restart_thermal_memory":0,"restart_pft_frozen":0,"restart_bgc_queue":0,"restart_growingttime":0,"restart_debug_log":0,"d2m_transfer_cn":0,"d2m_transfer_cn_mode":0}' b2 >/dev/null || exit 1
for x in L3 A2; do python3 $S/prep109.py R $x "{$T1,$F5,$G}" b2 >/dev/null || exit 1; done
python3 $S/prep109.py X G100 "{$T1,$F3,$G}" b2 >/dev/null || exit 1
bash $S/bk109.sh R prepA $t0
bash $S/run109.sh bins/binR109 900 W:ID10:10 R:L3:3 R:A2:2 X:G100:100
