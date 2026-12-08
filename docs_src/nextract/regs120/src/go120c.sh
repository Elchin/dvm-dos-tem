#!/bin/bash
# §120: (1) d2m probe: REF0 keys + d2m_transfer_gate 2 (d2m transfer off), 100 yr; compare yearly pools with REF0 y1-100 -> is the d2m donor flow ever active at HPC? (2) K_start dir (restart0 copy as output/restart-eq.nc, for an116 N0) (3) an116 scoring
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; D=~/tem-dev/nextract/wt/docs_src/nextract/regs120; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export LD_LIBRARY_PATH=$CONDA_PREFIX/lib
DIAG='"nleach_split_out":1,"bageq_diag":1'
python3 $S/prep120.py P gate2 "{$DIAG,\"d2m_transfer_gate\":2}" 100 | cut -c1-50; [ -d sites2/N2_T_R120_P_gate2 ] || exit 1
bash $S/run120.sh bins/binR117 600 P:gate2:100; grep -a EXIT sites2/N2_T_R120_P_gate2/run.log
python3 - <<P 2>&1 | grep -v -i warn
import netCDF4 as nc, numpy as np
A="sites2/N2_T_R120_T_REF0/output/"; B="sites2/N2_T_R120_P_gate2/output/"
for v in ("SOMCR","SOMPR","SOMA","SOMRAWC","ORGN","AVLN","NLOST","DEEPC","MINEC","SHLWC"):
    f=v+"_yearly_sc.nc"; x=np.ma.filled(nc.Dataset(A+f)[v][:100].astype(float),np.nan); y=np.ma.filled(nc.Dataset(B+f)[v][:].astype(float),np.nan)
    print(v, "maxabs diff gate2 vs REF0 y1-100:", float(np.nanmax(np.abs(x-y))), "scale", float(np.nanmax(np.abs(x))))
P
mkdir -p sites2/N2_T_R120_K_start/output; cp sites2/N2_T_R120_T_REF0/restart_in/restart-eq.nc sites2/N2_T_R120_K_start/output/restart-eq.nc; cp -r sites2/N2_T_R120_T_REF0/params sites2/N2_T_R120_K_start/params
bash $S/bk120.sh P probe $t0; t1=$(date +%s.%N); P=N2_T_R120_T_
for w in "50 150" "200 300"; do set -- $w; echo "== an116 years $(($1+1))-$2"; LAYERS=1,5,5,8 CKSITE=N2_T_R120_K_start CMT=1 REFSITE=${P}REF python3 $S/an116.py $D/an116_$2.json $1 $2 RI=${P}RI REF=${P}REF REF0=${P}REF0 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-900; done
bash $S/bk120.sh T score116 $t1
