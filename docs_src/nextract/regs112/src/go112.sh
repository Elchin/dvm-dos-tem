#!/bin/bash
# S112 on binR110: extend R111 RI200 / REF200 by 100 yr from copies of their yr-200 restarts (F1-F5; RI re-init carried/skipped); score y201-300 (an102 + an112).
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
RESTART_SITE=N2_T_R111_X_RI200 python3 $S/prep112.py X RI300 "{$T1,$F5,$RI}" b2 >/dev/null || exit 1
RESTART_SITE=N2_T_R111_X_REF200 python3 $S/prep112.py X REF300 "{$T1,$F5}" b2 >/dev/null || exit 1
ls sites2/N2_T_R112_X_RI300/restart_in/ | tr "\n" " "; echo; bash $S/bk112.sh R prep $t0
bash $S/run112.sh bins/binR110 1200 X:RI300:100 X:REF300:100
grep -h ORGREINIT sites2/N2_T_R112_X_RI300/run.log
t1=$(date +%s.%N); source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 $S/an102.py ~/tem-dev/nextract/wt/docs_src/nextract/regs112/an102_s112.json F 0 100 N2_T_R112_X_REF300 N2_T_R112_X_REF300 N2_T_R112_X_RI300 2>&1 | grep -v Warn | tail -4 | cut -c1-900
python3 $S/an112.py 2>&1 | tail -2
bash $S/bk112.sh R score $t1; cat out/N2_T_R112_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL", s}'
