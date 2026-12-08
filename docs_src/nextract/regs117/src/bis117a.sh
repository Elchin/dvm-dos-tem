#!/bin/bash
# S117 part 2 setup: short regression case (TVC_Warming_nfeed copy, n_spin 2, n_main 2; same protocol otherwise) and the first check that it shows
# both differences (binP29CNN = production vs binR85); bisect worktree bis117 (detached at 29f26b5d, mine); record the prod_wt dirty diff (read-only). Booked.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=$N/wt/docs_src/nextract/regs117; R=$T/regr117; [ -e $R ] && exit 1; mkdir -p $R/cs
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
t0=$(date +%s.%N); cp -r $T/regr71/cs/TVC_OFF $R/cs/TVC_SHORT
python3 - <<P
import json; p="$R/cs/TVC_SHORT/case.json"; d=json.load(open(p)); d["n_spin"]=2; d["n_main"]=2; d["s117_note"]="copy of regr71/cs/TVC_OFF with n_spin 2, n_main 2 (bisect short regression)"; json.dump(d,open(p,"w"),indent=1)
P
git -C $N/prod_wt diff > $W/data/prod_wt_dirty_vs_29f26b5d.diff; git -C $N/prod_wt status --short > $W/data/prod_wt_status.txt; wc -l $W/data/prod_wt_dirty_vs_29f26b5d.diff
bash $S/bk117.sh X prep $t0
for a in P:binP29CNN Q85:binR85; do IFS=: read tag b <<< "$a"; ( t=$(date +%s.%N); python3 $T/src/nstarve/run_case_ns.py $T/bins/$b $R/cs/TVC_SHORT $R/$tag > $R/$tag.log 2>&1; bash $S/bk117.sh X run$tag $t ) & done; wait
t0=$(date +%s.%N); cat $R/P.log $R/Q85.log; python3 $T/src/nextract/ident_ne.py $R/P/spin000 $R/Q85/spin000 $R/P/main $R/Q85/main | cut -c1-400; bash $S/bk117.sh X ident0 $t0
