#!/bin/bash
# §120 main: REF0 / REF / RI single 300-yr sc continuations from copies of the S21H restart (+ RI chain S 150 + E 150), binR117, <=4 cores. Books prep, run, chain.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
for a in "T REF0 {$DIAG}" "T REF {$DIAG,$F5}" "T RI {$DIAG,$F5,$RI}"; do set -- $a; python3 $S/prep120.py $1 $2 "$3" 300 | cut -c1-60; [ -d sites2/N2_T_R120_$1_$2 ] || exit 1; done
python3 $S/prep120.py S RI "{$DIAG,$F5,$RI}" 150 0 | cut -c1-60; [ -d sites2/N2_T_R120_S_RI ] || exit 1
bash $S/bk120.sh T prep $t0; t1=$(date +%s.%N)
bash $S/run120.sh bins/binR117 1500 T:REF0:300 T:REF:300 T:RI:300 S:RI:150
for s in T_REF0 T_REF T_RI S_RI; do echo "$s: $(grep -a -h 'EXIT\|ORGREINIT' sites2/N2_T_R120_$s/run.log | tr '\n' ' ' | cut -c1-120)"; done
bash $S/bk120.sh T main $t1; t2=$(date +%s.%N)
RSITE=N2_T_R120_S_RI python3 $S/prep120.py E RI "{$DIAG,$F5,$RI}" 150 150 | cut -c1-60; [ -d sites2/N2_T_R120_E_RI ] || exit 1
bash $S/run120.sh bins/binR117 1500 E:RI:150
echo "E_RI: $(grep -a -h 'EXIT\|ORGREINIT' sites2/N2_T_R120_E_RI/run.log | tr '\n' ' ' | cut -c1-160)"; ls sites2/N2_T_R120_E_RI/restart_in sites2/N2_T_R120_E_RI/output | grep -v "_eq.nc\|_sc.nc" | tr '\n' ' '
bash $S/bk120.sh T chain $t2
