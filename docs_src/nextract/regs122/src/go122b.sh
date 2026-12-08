#!/bin/bash
# §122 checks: K0 switches-off (binR117 vs existing S22 base output, binT), sidecar/N added by layer, chain vs single equality, restart layer map.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; F=~/tem-dev/fixab_check; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib REG_EXTRA_ENV="TEM_RICH_DIAG=1"; mkdir -p regr122
( python3 $F/wt_tests_regression/run_case.py $(readlink -f bins/binR117) $F/cs_base/TVC_Warming_nfeed $T/regr122/K0 > regr122/K0.log 2>&1
  grep -a -h EXIT regr122/K0/spin000/run.log regr122/K0/main/run.log; python3 $S/cmp117.py $F/out/base/TVC_Warming_nfeed $T/regr122/K0 > regr122/K0_cmp.json 2>&1; head -c 400 regr122/K0_cmp.json; echo
  python3 -c "import time,sys; print('WALL=%.2f' % (time.time()-float(sys.argv[1])))" $t0 > out/N2_T_R122_K_runK0.time ) &
cat sites2/N2_T_R122_T_OI/output/restart-eq.nc.orgreinit.txt; echo --; diff <(cat sites2/N2_T_R122_T_OI/output/restart-eq.nc.orgreinit.txt) <(cat sites2/N2_T_R122_E_OI/output/restart-eq.nc.orgreinit.txt) && echo "E sidecar == S sidecar"; ls sites2/N2_T_R122_E_OI/restart_in | tr "\n" " "; echo
python3 - <<P 2>&1 | grep -v -i warn
import netCDF4 as nc, numpy as np
d=nc.Dataset("sites2/N2_T_R122_T_OI/restart_in/restart-eq.nc"); t=np.asarray(d["TYPEsoil"][0,0,:14]); dz=np.asarray(d["DZsoil"][0,0,:14])
C=sum(np.asarray(d[k][0,0,:14],float) for k in ("rawc","soma","sompr","somcr")); N=np.asarray(d["orgn"][0,0,:14],float)
print("types",t.tolist()); print("dz",np.round(dz,3).tolist()); print("C",np.round(C,0).tolist()); print("N",np.round(N,2).tolist()); print("CN",[round(float(c/n),1) if n>0 else None for c,n in zip(C,N)])
o=[i for i in range(len(t)) if t[i] in (1,2)]; m=[i for i in range(len(t)) if t[i]==3][:3]; print("organic",o,"mineral3",m, "LAYERS=%d,%d,%d,%d"%(o[0],o[-1]+1,m[0],m[0]+3))
a=nc.Dataset("sites2/N2_T_R122_T_OI/output/restart-sc.nc"); b=nc.Dataset("sites2/N2_T_R122_E_OI/output/restart-sc.nc"); bad=[k for k in a.variables if not np.array_equal(np.ma.filled(a[k][:].astype(float),np.nan),np.ma.filled(b[k][:].astype(float),np.nan),equal_nan=True)]
print("chain vs single restart vars",len(a.variables),"differ",bad[:5])
for r in ("REF","REF0","OI"):
    q=nc.Dataset("sites2/N2_T_R122_T_%s/output/restart-sc.nc"%r); print(r,"end orgn organic layers",np.round(np.asarray(q["orgn"][0,0,:8],float),1).tolist())
P
wait
bash $S/bk122.sh K checks $t0
