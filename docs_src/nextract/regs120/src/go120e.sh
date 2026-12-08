#!/bin/bash
# §120 probe 3: extreme RI target (5, mode 2) for the full 300 yr from the S21H restart; any difference from REF means the d2m donor flow occurs at some point.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'; F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
python3 $S/prep120.py P ri5x300 "{$DIAG,$F5,\"d2m_transfer_cn\":1,\"d2m_transfer_cn_target\":5,\"d2m_transfer_cn_mode\":2}" 300 | cut -c1-30
bash $S/run120.sh bins/binR117 600 P:ri5x300:300
md5sum sites2/N2_T_R120_T_REF/output/restart-sc.nc sites2/N2_T_R120_P_ri5x300/output/restart-sc.nc | cut -c1-12
bash $S/bk120.sh P probe3 $t0
