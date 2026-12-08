#!/bin/bash
# S117 part 1 checks with binR117: (c) RI F1-F5 chain 150+150 run from a working folder OTHER than the site folder (fresh empty dirs cwd117/S, cwd117/E,
# -f <abs site>/config.js), vs §113 and §116 chains bitwise + sidecars in <output_dir>; nothing written to the cwd. (a) standard regression N3 (switches absent)
# vs §116 N2 (binR116b). <= 2 cores. Booked.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; R=$T/regr116; [ -e $R/N3 ] && exit 1; [ -e $T/cwd117 ] && exit 1; mkdir -p $T/cwd117/S $T/cwd117/E
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
sed "s/R116/R117/g; s/r116/r117/g" $S/prep116.py > $S/prep117.py
( t=$(date +%s.%N); python3 $T/src/nstarve/run_case_ns.py bins/binR117 $T/regr71/cs/TVC_OFF $R/N3 > $R/N3.log 2>&1; echo "EXIT=$?" >> $R/N3.log; bash $S/bk117.sh G runN3 $t ) &
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
runx() { ph=$1; tag=$2; y=$3; d=$T/sites2/N2_T_R117_${ph}_$tag; t=$(date +%s.%N)
  ( cd $T/cwd117/$ph && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 1200 $T/bins/binR117 -f $d/config.js -l fatal -p 0 -e $y -s 0 -t 0 -n 0 > $d/run.log 2>&1; echo EXIT=$? >> $d/run.log )
  bash $S/bk117.sh $ph run$tag $t; echo "$ph $tag $(tail -1 $d/run.log)"; }
t0=$(date +%s.%N); python3 $S/prep117.py S RIc "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; bash $S/bk117.sh S prep $t0
runx S RIc 150
t0=$(date +%s.%N); RESTART_SITE=N2_T_R117_S_RIc python3 $S/prep117.py E RIcx "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1; bash $S/bk117.sh E prep $t0
runx E RIcx 150
wait; t0=$(date +%s.%N)
echo "== cwd contents after the runs (expect empty)"; find $T/cwd117 -type f | head; echo "files: $(find $T/cwd117 -type f | wc -l)"
grep -a -h ORGREINIT sites2/N2_T_R117_S_RIc/run.log sites2/N2_T_R117_E_RIcx/run.log | cut -c1-100
echo "== (c) chain from other cwd vs §113 and §116"
python3 $T/src/nextract/ident_ne.py sites2/N2_T_R117_S_RIc/output sites2/N2_T_R113_S_RIc/output sites2/N2_T_R117_E_RIcx/output sites2/N2_T_R113_E_RIcx/output sites2/N2_T_R117_S_RIc/output sites2/N2_T_R116_S_RIc2/output sites2/N2_T_R117_E_RIcx/output sites2/N2_T_R116_E_RIcx2/output | tee $R/ident_chain117.txt | cut -c1-300
for s in S_RIc E_RIcx; do for f in sites2/N2_T_R113_$s/output/restart-eq.nc.*; do x=$(basename $f); cmp -s $f sites2/N2_T_R117_$s/output/$x && echo "sidecar $s $x same" || echo "sidecar $s $x DIFF/missing"; done; ls sites2/N2_T_R117_$s/output/ | grep "restart-eq.nc\." | tr "\n" " "; echo; done
echo "== (a) switches-off regression N3 (binR117) vs §116 N2 (binR116b)"; head -1 $R/N3.log
python3 $T/src/nextract/ident_ne.py $R/N2/spin000 $R/N3/spin000 $R/N2/main $R/N3/main | tee $R/ident_N2N3.txt | cut -c1-300
bash $S/bk117.sh A ident $t0
cat out/N2_T_R117_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL117", s}'; echo GO117A_DONE
