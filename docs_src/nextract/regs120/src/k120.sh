#!/bin/bash
# §120 K0: switches-off check. binR117 on the archived S21H case (20-yr spin000 + main n150) vs the existing fixab_check base output (binT = tip 66cfec02).
T=~/tem-dev/hg_t2; F=~/tem-dev/fixab_check; cd $T; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib REG_EXTRA_ENV="TEM_RICH_DIAG=1"
[ -e regr120/K0 ] && { echo exists; exit 4; }; mkdir -p regr120
BN=$(readlink -f bins/binR117)
python3 $F/wt_tests_regression/run_case.py $BN $F/cs_base/HPC_Warming_nfeed $T/regr120/K0 > regr120/K0.log 2>&1
cat regr120/K0.log; grep -a -h EXIT regr120/K0/spin000/run.log regr120/K0/main/run.log
python3 src/init/cmp117.py $F/out/base/HPC_Warming_nfeed $T/regr120/K0 > regr120/K0_cmp.json 2>&1; head -c 1500 regr120/K0_cmp.json
bash /home/ejafarov/tem-dev/hg_t2/src/init/bk120.sh K runK0 $t0
