#!/bin/bash
# S114 stage 2: chosen value C46 -> (a) 150-yr continuation E:C46x from a copy of the S:C46 yr-150 restart (F1-F5 throughout = 300-yr continuous chain, re-init carried);
# (b) 50+50 exactness check: C:L100 (CK, 100 yr) vs C:A50 (CK, 50 yr) -> C:B50 (copy of A50 restart, 50 yr); (c) relinked unit suite (b110 Soil_Bgc.o) in parallel.
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
RESTART_SITE=N2_T_R114_S_C46 CNEVENBR=46 python3 $S/prep114.py E C46x "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
for x in L100 A50; do CNEVENBR=46 python3 $S/prep114.py C $x "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; done
bash $S/bk114.sh R prepB $t0
( bash $S/ut114.sh > out/ut114.log 2>&1 ) &
bash $S/run114.sh bins/binR110 1200 E:C46x:150 C:L100:100 C:A50:50
t1=$(date +%s.%N); RESTART_SITE=N2_T_R114_C_A50 CNEVENBR=46 python3 $S/prep114.py C B50 "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; bash $S/bk114.sh R prepC $t1
bash $S/run114.sh bins/binR110 900 C:B50:50
wait
t2=$(date +%s.%N); D=sites2; source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 $S/cmp100.py $D/N2_T_R114_C_B50/output $D/N2_T_R114_C_L100/output > ~/tem-dev/nextract/wt/docs_src/nextract/regs114/cmp_L_B.txt 2>&1; tail -1 ~/tem-dev/nextract/wt/docs_src/nextract/regs114/cmp_L_B.txt | cut -c1-80; grep -o "DIFF.*" ~/tem-dev/nextract/wt/docs_src/nextract/regs114/cmp_L_B.txt | cut -c1-200
grep -h ORGREINIT $D/N2_T_R114_C_A50/run.log $D/N2_T_R114_C_B50/run.log $D/N2_T_R114_E_C46x/run.log
bash $S/bk114.sh R cmp $t2; cat out/ut114.log
cat out/N2_T_R113_*.time out/N2_T_R114_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL (R113+R114)", s}'
