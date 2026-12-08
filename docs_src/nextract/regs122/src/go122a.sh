#!/bin/bash
# §122: TVC S22 Warming_nfeed (CMT51), binR117, sc-stage continuations from COPIES of the S22 spinP2 restart (B/L09 final.nc = restart0.nc):
# REF0 (record + diagnostics), REF (+F1-F5), OI (REF + org_reinit_cn 1 target 55; d2m_transfer_cn NOT on), single 300 yr; OI chain S150 + E150; K0 switches-off check.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
OI='"org_reinit_cn":1,"org_reinit_cn_target":55'
for a in "T REF0 {$DIAG}" "T REF {$DIAG,$F5}" "T OI {$DIAG,$F5,$OI}"; do set -- $a; python3 $S/prep122.py $1 $2 "$3" 300 | cut -c1-60; [ -d sites2/N2_T_R122_$1_$2 ] || exit 1; done
python3 $S/prep122.py S OI "{$DIAG,$F5,$OI}" 150 0 | cut -c1-60; [ -d sites2/N2_T_R122_S_OI ] || exit 1
bash $S/bk122.sh T prep $t0; t1=$(date +%s.%N)
bash $S/run122.sh bins/binR117 1500 T:REF0:300 T:REF:300 T:OI:300 S:OI:150
for s in T_REF0 T_REF T_OI S_OI; do echo "$s: $(grep -a -h 'EXIT\|ORGREINIT\|FATAL' sites2/N2_T_R122_$s/run.log | tr '\n' ' ' | cut -c1-140)"; done
bash $S/bk122.sh T main $t1; t2=$(date +%s.%N)
RSITE=N2_T_R122_S_OI python3 $S/prep122.py E OI "{$DIAG,$F5,$OI}" 150 150 | cut -c1-60; [ -d sites2/N2_T_R122_E_OI ] || exit 1
bash $S/run122.sh bins/binR117 1500 E:OI:150
echo "E_OI: $(grep -a -h 'EXIT\|ORGREINIT\|FATAL' sites2/N2_T_R122_E_OI/run.log | tr '\n' ' ' | cut -c1-160)"; ls sites2/N2_T_R122_T_OI/output | grep -v "_eq.nc\|_sc.nc" | tr '\n' ' '
bash $S/bk122.sh T chain $t2
for s in T_REF0 T_REF T_OI S_OI E_OI; do ln -s restart-sc.nc sites2/N2_T_R122_$s/output/restart-eq.nc 2>/dev/null; done
