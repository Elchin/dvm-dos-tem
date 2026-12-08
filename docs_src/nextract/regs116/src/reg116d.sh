#!/bin/bash
# S116 diagnosis of the production-vs-branch regression difference: same protocol with binR91 (= build of feat/hg-nextract code at §91, last code commit
# in the wt before this branch) and binR85 (b85 base objects); compare with P (production) and N2 (binR116b). 2 cores.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; R=$T/regr116; [ -e $R/Q91 ] && exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
md5sum bins/binR91 bins/binR85
for a in Q91:binR91 Q85:binR85; do IFS=: read tag b <<< "$a"
  ( t=$(date +%s.%N); python3 $T/src/nstarve/run_case_ns.py bins/$b $T/regr71/cs/TVC_OFF $R/$tag > $R/$tag.log 2>&1; echo "EXIT=$?" >> $R/$tag.log; bash $S/bk116.sh G run$tag $t ) & done; wait
t0=$(date +%s.%N); head -1 $R/Q91.log $R/Q85.log
for x in Q91 Q85; do echo "== $x vs N2 (branch)"; python3 $T/src/nextract/ident_ne.py $R/$x/spin000 $R/N2/spin000 $R/$x/main $R/N2/main | cut -c1-260
  echo "== $x vs P (production)"; python3 $T/src/nextract/ident_ne.py $R/$x/spin000 $R/P/spin000 $R/$x/main $R/P/main | cut -c1-260; done
python3 - <<P
import netCDF4 as nc, numpy as np
R="$R"
for v in ("GPP_monthly_sc","ALD_yearly_sc","AVLN_yearly_sc"):
    a=np.asarray(nc.Dataset(f"{R}/P/main/output/{v}.nc")[v.split("_")[0]][:]); b=np.asarray(nc.Dataset(f"{R}/N2/main/output/{v}.nc")[v.split("_")[0]][:])
    d=np.abs(a-b).reshape(a.shape[0],-1).max(1); i=np.argmax(d>0) if (d>0).any() else -1
    print(v, "first differing step", i, "max |d|", float(d.max()), "rel", float(d.max()/max(1e-30,np.abs(a).max())))
P
bash $S/bk116.sh A diagreg $t0
