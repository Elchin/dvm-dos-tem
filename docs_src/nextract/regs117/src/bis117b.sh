#!/bin/bash
# S117 part 2: worktree bis117 (mine, detached at 29f26b5d); external/ copied from b85 (gitignored, needed by later Makefiles); reference = clean 29f26b5d
# build + short run (vs production binP29CNN too); then end check at 0ddb8952 (= b85 source) and the first-parent search, CRIT any.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; cd $T
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
[ -e $N/bis117 ] && exit 1; t0=$(date +%s.%N)
git -C $N/wt worktree add --detach $N/bis117 29f26b5d || exit 1; cp -r $N/b85/external $N/bis117/external; bash $S/bk117.sh Y prep $t0
python3 $S/bis117.py test 29f26b5d || exit 1
python3 - <<P
import json; p="$T/regr117/bisect_state.json"; s=json.load(open(p)); s["REF"]=s["29f26b5d"]["rundir"]; s["29f26b5d"]["verdict"]="same"; json.dump(s,open(p,"w"),indent=1)
P
t0=$(date +%s.%N); echo "== clean 29f26b5d vs production binP29CNN (short)"; python3 $S/cmp117.py $T/regr117/P $T/regr117/run_29f26b5d; echo "== clean 29f26b5d vs binR85 (short)"; python3 $S/cmp117.py $T/regr117/run_29f26b5d $T/regr117/Q85; bash $S/bk117.sh Y cmp0 $t0
python3 $S/bis117.py test 0ddb8952
echo BIS117B_DONE
