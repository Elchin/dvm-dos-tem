#!/bin/bash
# bis117d = bis117c retry 2: placeholder obj/TEM.o for make -n; tf assignment fixed in bis117.py.
# S117 part 2 retry (bis117b.sh: the first build used system g++ via the Makefile default, failed; checkout to 0ddb8952 refused because my copied
# external/ExternalReadMe.txt is tracked there): failed state + copied external moved aside; build with CC=$CXX; only external/Fireweed, Burnup copied.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; cd $T
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; export REG_LD_LIBRARY_PATH=$CONDA_PREFIX/lib
t0=$(date +%s.%N); mkdir -p $T/regr117/_aside $N/_aside117; mv $T/regr117/bisect_state.json $T/regr117/_aside/bisect_state_try2.json; true
git -C $N/bis117 status --short | head -3; bash $S/bk117.sh Y prep3 $t0
python3 $S/bis117.py test 29f26b5d || exit 1
python3 - <<P
import json; p="$T/regr117/bisect_state.json"; s=json.load(open(p)); s["REF"]=s["29f26b5d"]["rundir"]; s["29f26b5d"]["verdict"]="same"; json.dump(s,open(p,"w"),indent=1)
P
t0=$(date +%s.%N); echo "== clean 29f26b5d vs production binP29CNN (short)"; python3 $S/cmp117.py $T/regr117/P $T/regr117/run_29f26b5d; echo "== clean 29f26b5d vs binR85 (short)"; python3 $S/cmp117.py $T/regr117/run_29f26b5d $T/regr117/Q85; bash $S/bk117.sh Y cmp0b $t0
python3 $S/bis117.py test 0ddb8952
echo BIS117C_DONE
