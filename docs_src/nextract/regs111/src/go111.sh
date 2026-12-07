#!/bin/bash
# S111 on binR110: RI 50+50 chain (L100, A50 from CK copy; B50 from A, F1-F5, re-init carried/skipped) + RI200 and REF200 (F1-F3; 200 yr, cap) + scoring (an102 gates/§8, an111 layers).
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
F3='"restart_thermal_memory":1,"restart_pft_frozen":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
for x in L100 A50; do python3 $S/prep111.py C $x "{$T1,$F5,$RI}" b2 >/dev/null || exit 1; done
python3 $S/prep111.py X RI200 "{$T1,$F3,$RI}" b2 >/dev/null || exit 1
python3 $S/prep111.py X REF200 "{$T1,$F3}" b2 >/dev/null || exit 1
bash $S/bk111.sh R prepA $t0
bash $S/run111.sh bins/binR110 1800 X:RI200:200 X:REF200:200 C:L100:100 C:A50:50
t1=$(date +%s.%N); RESTART_SITE=N2_T_R111_C_A50 python3 $S/prep111.py C B50 "{$T1,$F5,$RI}" b2 >/dev/null || exit 1; bash $S/bk111.sh R prepB $t1
bash $S/run111.sh bins/binR110 900 C:B50:50
t2=$(date +%s.%N); D=sites2; source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 $S/cmp100.py $D/N2_T_R111_C_L100/output $D/N2_T_R111_C_B50/output > ~/tem-dev/nextract/wt/docs_src/nextract/regs111/cmp_L_B.txt 2>&1; tail -1 ~/tem-dev/nextract/wt/docs_src/nextract/regs111/cmp_L_B.txt | cut -c1-60; grep -o "DIFF.*" ~/tem-dev/nextract/wt/docs_src/nextract/regs111/cmp_L_B.txt | cut -c1-200
grep -h ORGREINIT $D/N2_T_R111_C_A50/run.log $D/N2_T_R111_C_B50/run.log $D/N2_T_R111_X_RI200/run.log
bash $S/bk111.sh R cmp $t2; t3=$(date +%s.%N)
python3 $S/an102.py ~/tem-dev/nextract/wt/docs_src/nextract/regs111/an102_s111.json F 100 200 N2_T_R111_X_REF200 N2_T_R111_X_REF200 N2_T_R111_X_RI200 2>&1 | tail -6 | cut -c1-900
python3 $S/an111.py 2>&1 | tail -6
bash $S/bk111.sh R score $t3; cat out/N2_T_R111_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL", s}'
