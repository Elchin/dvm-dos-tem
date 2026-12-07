#!/bin/bash
# S109 (t333u): G arm with guard 1.20 (explicit key; binR109b default still 1.10), alpha 1, tgt 25, then scoring an109b.py.
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
python3 $S/prep109.py X G12 '{"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3,"restart_thermal_memory":1,"restart_pft_frozen":1,"d2m_transfer_cn":1,"d2m_transfer_cn_alpha":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":1,"d2m_transfer_cn_guard":1.2}' b2 >/dev/null || exit 1
bash $S/bk109.sh X prepG12 $t0; bash $S/run109.sh bins/binR109b 300 X:G12:100
t1=$(date +%s.%N); source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
mv ~/tem-dev/nextract/wt/docs_src/nextract/regs109/an109.json ~/tem-dev/nextract/wt/docs_src/nextract/regs109/_aside/ 2>/dev/null
python3 $S/an109b.py 2>&1 | tail -2; bash $S/bk109.sh R score2 $t1
cat out/N2_T_R109_*.time out/N2_T_R108_G_s109r*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL", s}'
