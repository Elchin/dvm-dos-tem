#!/bin/bash
# §120 probe 2: is the d2m mode-2 hook reached at HPC? 10-yr REF vs RI with an extreme target (5) and with gate 3 (donor full), from copies of the S21H restart.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'; RI5='"d2m_transfer_cn":1,"d2m_transfer_cn_target":5,"d2m_transfer_cn_mode":2'
python3 $S/prep120.py P ref10 "{$DIAG}" 10 | cut -c1-30; python3 $S/prep120.py P ri5 "{$DIAG,$RI5}" 10 | cut -c1-30; python3 $S/prep120.py P ri5g3 "{$DIAG,$RI5,\"d2m_transfer_gate\":3}" 10 | cut -c1-30; python3 $S/prep120.py P ref10g3 "{$DIAG,\"d2m_transfer_gate\":3}" 10 | cut -c1-30
bash $S/run120.sh bins/binR117 300 P:ref10:10 P:ri5:10 P:ri5g3:10 P:ref10g3:10
md5sum sites2/N2_T_R120_P_{ref10,ri5,ref10g3,ri5g3}/output/restart-sc.nc | cut -c1-12,50-120
python3 - <<P 2>&1 | grep -v -i warn
import netCDF4 as nc, numpy as np
for a,b in (("ref10","ri5"),("ref10g3","ri5g3"),("ref10","ref10g3")):
    A="sites2/N2_T_R120_P_%s/output/"%a; B="sites2/N2_T_R120_P_%s/output/"%b
    f="RHSOM_monthly_sc.nc"; x=np.ma.filled(nc.Dataset(A+f)["RHSOM"][:].astype(float),np.nan); y=np.ma.filled(nc.Dataset(B+f)["RHSOM"][:].astype(float),np.nan)
    print(a,b,"RHSOM maxdiff", float(np.nanmax(np.abs(x-y))), "sum", float(np.nansum(x)), float(np.nansum(y)))
P
bash $S/bk120.sh P probe2 $t0
