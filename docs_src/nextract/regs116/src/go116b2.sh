#!/bin/bash
# S116b (go116b2 = go116b.sh after prep116s.py stopped at the record step) with binR116b: (a) regression run N2 (binR116b, switches absent) vs production P (regr116/P, same day); (c) RI F1-F5 chain again (S RIc2, E RIcx2) vs §113;
# (6) CMT05 second-CMT control spin-up N2_T_R116_T5_K pr100 + eq1000 (CK protocol: control config, then REF/RI continuations in go116c.sh). <= 3 cores.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; R=$T/regr116; [ -e sites2/N2_T_R116_S_RIc2 ] && exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
t0=$(date +%s.%N); python3 $S/rec116s.py || exit 1; bash $S/bk116.sh T prep $t0   # prep116s.py stopped at its record (go116b.sh); regression N2 already running from go116b.sh
( t=$(date +%s.%N); cd sites2/N2_T_R116_T5_K && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 1500 $T/bins/binR116b -f config.js -l fatal -p 100 -e 1000 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log; bash $S/bk116.sh T runK $t ) &
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
t0=$(date +%s.%N); python3 $S/prep116.py S RIc2 "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; bash $S/bk116.sh S prep2 $t0
bash $S/run116.sh bins/binR116b 1200 S:RIc2:150
t0=$(date +%s.%N); RESTART_SITE=N2_T_R116_S_RIc2 python3 $S/prep116.py E RIcx2 "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; bash $S/bk116.sh E prep2 $t0
bash $S/run116.sh bins/binR116b 1200 E:RIcx2:150
t0=$(date +%s.%N)
sleep 1; while [ ! -s $R/N2/meta.json ] || ! grep -q finished $R/N2/meta.json; do sleep 5; done
echo "== (a2) production P vs binR116b N2 (switches absent)"; head -1 $R/N2.log; python3 $T/src/nextract/ident_ne.py $R/P/spin000 $R/N2/spin000 $R/P/main $R/N2/main | tee $R/ident_PN2.txt | cut -c1-500
echo "== (c2) chain binR116b vs §113"; python3 $T/src/nextract/ident_ne.py sites2/N2_T_R116_S_RIc2/output sites2/N2_T_R113_S_RIc/output sites2/N2_T_R116_E_RIcx2/output sites2/N2_T_R113_E_RIcx/output | tee $R/ident_chain2.txt | cut -c1-400
for s in S_RIc:S_RIc2 E_RIcx:E_RIcx2; do a=${s%%:*}; b=${s##*:}; for f in sites2/N2_T_R113_$a/output/restart-eq.nc.*; do x=$(basename $f); cmp -s $f sites2/N2_T_R116_$b/output/$x && echo "sidecar $b $x same" || echo "sidecar $b $x DIFF"; done; done
grep -a -h ORGREINIT sites2/N2_T_R116_S_RIc2/run.log sites2/N2_T_R116_E_RIcx2/run.log | cut -c1-100
bash $S/bk116.sh A ident2 $t0
echo GO116B_CHECKS_DONE; wait
tail -3 sites2/N2_T_R116_T5_K/run.log; ls sites2/N2_T_R116_T5_K/output | head -50 | tr "\n" " "
cat out/N2_T_R116_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL116", s}'
echo GO116B_DONE
