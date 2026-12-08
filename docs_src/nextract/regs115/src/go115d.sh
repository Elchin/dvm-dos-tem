#!/bin/bash
# S115 attribution diag: REF (T1+F5), RI and C45 re-run 150 yr from a copy of the CK restart with output-only yearly RHSOM by layer (RHLAYER=1). Model state must equal R113 RIc / C45 (checked).
S=~/tem-dev/hg_t2/src/init; cd ~/tem-dev/hg_t2; t0=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RI='"d2m_transfer_cn":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":2,"org_reinit_cn":1,"org_reinit_cn_target":55'
RHLAYER=1 python3 $S/prep115.py D REFd "{$T1,$F5}" b2 | cut -c1-40 || exit 1
RHLAYER=1 python3 $S/prep115.py D RId "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
RHLAYER=1 CNEVENBR=45 python3 $S/prep115.py D C45d "{$T1,$F5,$RI}" b2 | cut -c1-40 || exit 1
bash $S/bk115.sh R prepD $t0
bash $S/run115.sh bins/binR110 1200 D:REFd:150 D:RId:150 D:C45d:150
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 -c "
import netCDF4 as nc, numpy as np
for a,b in ((\"N2_T_R115_D_RId\",\"N2_T_R113_S_RIc\"),(\"N2_T_R115_D_C45d\",\"N2_T_R113_S_C45\")):
  x=nc.Dataset(\"sites2/%s/output/ORGN_yearly_eq.nc\"%a)[\"ORGN\"][:]; y=nc.Dataset(\"sites2/%s/output/ORGN_yearly_eq.nc\"%b)[\"ORGN\"][:]; print(a, \"vs\", b, \"ORGN identical\", bool((np.asarray(x)==np.asarray(y)).all()))
"
