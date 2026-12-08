#!/bin/bash
# §120 smoke: RI + F1-F5 + diag, 5 sc years from a copy of the S21H restart (checks key parsing, F-switch without sidecars, sidecars to output dir)
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
python3 $S/prep120.py X smoke2 "{$DIAG,$F5,$RI}" 5 | cut -c1-300; [ -d sites2/N2_T_R120_X_smoke2 ] || exit 1
bash $S/run120.sh bins/binR117 600 X:smoke2:5
d=sites2/N2_T_R120_X_smoke2; tail -3 $d/run.log | cut -c1-300; grep -a -i "ORGREINIT\|FATAL\|cannot\|EXIT" $d/run.log | head | cut -c1-200; ls $d/output | grep -v "_eq.nc\|_sc.nc"
bash $S/bk120.sh X prepsmoke2 $t0
