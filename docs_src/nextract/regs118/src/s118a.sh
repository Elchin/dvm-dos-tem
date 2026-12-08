#!/bin/bash
# S118: Hg-off variant of TVC_SHORT (hg_tracer 0, hg_mehg 0 in both stage configs): do the two differences separate?
T=~/tem-dev/hg_t2; R=$T/regr118; B=$T/bins117; P=$T/bins/binP29CNN; cd $T
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
bk() { f=$T/out/N2_T_R118_$1.time; [ -e $f ] && { echo "time exists $f"; exit 4; }; python3 -c "import sys;print('WALL=%.2f'%float(sys.argv[1]))" $2 > $f; }
mkdir -p $R/cs; C=$R/cs/TVC_SHORT_NOHG; [ -e $C ] && { echo "exists $C"; exit 3; }
t0=$(date +%s.%N)
cp -r $T/regr117/cs/TVC_SHORT $C
python3 - <<PY
import json,re,os
C="$C"; j=json.load(open(C+"/case.json")); print(j["stage_root"])
for st in ("spinup","main"):
    for d in (C+"/"+st+"/config",):
        p=d+"/config.js"; t=open(p).read(); n=t.count('"hg_tracer": 1'); t=t.replace('"hg_tracer": 1','"hg_tracer": 0').replace('"hg_mehg": 1','"hg_mehg": 0'); open(p,"w").write(t); print(p,n)
PY
bk Y_prepNOHG $(python3 -c "import time;print(time.time()-$t0)")
declare -A BIN=( [P]=$P [B0ddb8952]=$B/bin_0ddb8952 [Be570a3e9]=$B/bin_e570a3e9 [B66cfec02]=$B/bin_66cfec02 [Bdc738c44]=$B/bin_dc738c44 )
for tag in P B0ddb8952 Be570a3e9 B66cfec02; do
  /usr/bin/time -f "%U %S %e" -o $R/t_$tag python3 $T/src/nstarve/run_case_ns.py ${BIN[$tag]} $C $R/run_$tag > $R/$tag.log 2>&1 &
done; wait
for tag in P B0ddb8952 Be570a3e9 B66cfec02; do bk Y_run_$tag $(awk '{print $1+$2}' $R/t_$tag); tail -1 $R/$tag.log | cut -c1-100; done
t0=$(date +%s.%N)
for tag in B0ddb8952 Be570a3e9 B66cfec02; do echo "== NOHG $tag vs P"; python3 $T/src/init/cmp117.py $R/run_P $R/run_$tag; done
bk Y_cmpNOHG $(python3 -c "import time;print(time.time()-$t0)")
