#!/bin/bash
# S116 step 2 checks with binR116 (branch build): (a) standard regression (run_case protocol: TVC_Warming_nfeed case copy, 20-yr spin + 75-yr main, n=75),
# production binP29CNN (P) vs binR116 switches absent (N) vs binR110 (O, pre-move); (b) F4 bad value FATAL; (c) RI F1-F5 chain 150+150 = §113 RIc/RIcx re-run, bitwise.
# <= 4 cores (3 regression runs + 1 chain run). Books every run (wall of 1-core runs) and the analysis into out/N2_T_R116_*.time.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; R=$T/regr116; [ -e $R ] && { echo regr116 exists; exit 1; }; mkdir -p $R
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
CASE=$T/regr71/cs/TVC_OFF; md5sum bins/binP29CNN bins/binR116 bins/binR110
for a in P:binP29CNN N:binR116 O:binR110; do IFS=: read tag b <<< "$a"
  ( t=$(date +%s.%N); python3 $T/src/nstarve/run_case_ns.py bins/$b $CASE $R/$tag > $R/$tag.log 2>&1; echo "EXIT=$?" >> $R/$tag.log; bash $S/bk116.sh G run$tag $t ) & done
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
t0=$(date +%s.%N); python3 $S/prep116.py S RIc "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
python3 $S/prep116.py V bad "{\"restart_bgc_queue\":2}" b2 | cut -c1-40 || exit 1; bash $S/bk116.sh S prep $t0
t=$(date +%s.%N); ( cd sites2/N2_T_R116_V_bad && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 timeout 60 $T/bins/binR116 -f config.js -l fatal -p 0 -e 1 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bash $S/bk116.sh V runbad $t
echo "BAD-VALUE: $(grep -a -h "FATAL\|EXIT" sites2/N2_T_R116_V_bad/run.log | head -3 | tr "\n" " ")"
bash $S/run116.sh bins/binR116 1200 S:RIc:150
t0=$(date +%s.%N); RESTART_SITE=N2_T_R116_S_RIc python3 $S/prep116.py E RIcx "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; bash $S/bk116.sh E prep $t0
bash $S/run116.sh bins/binR116 1200 E:RIcx:150
wait
t0=$(date +%s.%N)
grep -h "EXIT\|OK\|FAIL" $R/*.log | head; grep -a -h ORGREINIT sites2/N2_T_R116_S_RIc/run.log sites2/N2_T_R116_E_RIcx/run.log | cut -c1-160
echo "== (a) production vs branch (switches absent)"; python3 $T/src/nextract/ident_ne.py $R/P/spin000 $R/N/spin000 $R/P/main $R/N/main | tee $R/ident_PN.txt | cut -c1-400
echo "== production re-run vs §71 A (reproducibility)"; python3 $T/src/nextract/ident_ne.py $R/P/spin000 $T/regr71/A/spin000 $R/P/main $T/regr71/A/main | cut -c1-300
echo "== (c) §116 chain vs §113 chain"; python3 $T/src/nextract/ident_ne.py sites2/N2_T_R116_S_RIc/output sites2/N2_T_R113_S_RIc/output sites2/N2_T_R116_E_RIcx/output sites2/N2_T_R113_E_RIcx/output | tee $R/ident_chain.txt | cut -c1-400
for s in S_RIc E_RIcx; do for f in sites2/N2_T_R113_$s/output/restart-eq.nc.*; do b=$(basename $f); cmp -s $f sites2/N2_T_R116_$s/output/$b && echo "sidecar $s $b same" || echo "sidecar $s $b DIFF"; done; done
bash $S/bk116.sh A ident $t0
cat out/N2_T_R116_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL116", s}'
echo GO116A_DONE
