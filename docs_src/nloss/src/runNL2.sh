#!/bin/bash
# NLOSS copy of src/fconn/runFC2.sh: binNL1 default, ledgerNL.py (cap 0.30)
# F-P1..P4 copy of runFC.sh: ledgerFC2.py (FCONN used = 0.2141 + T - 14.6139), var cap check 0.06
# FCONN runs (binFC unless BINP; copy of src/t3/runT3.sh; mk_fc.py; hard cap 0.60 core-h via src/nloss/ledgerNL.py)
# was: T3 runs (binT3 unless BINP; copy of src/evd/runB.sh; mk_b.py; hard cap 1.0 core-h via src/t3/ledgerT3.py)
# was: Evasion B runs (binB; cap 0.45 via src/evd/ledgerB.py)
# was: Re-emission fix R runs (binR unless BINP; copy of src/doc2/runS.sh; mk_r.py; hard cap 0.7 core-h via src/evd/ledgerB.py)
# was: DOC step 2 runs (binS2 unless BINP); copy of src/doc/runD.sh: mk_doc.py (= mk_m2.py + DOC output rows), hard cap 1.0 core-h (src/evd/ledgerB.py;
# total cap 11.993). <= 4 processes. usage: runD.sh LABEL 'cmd1' 'cmd2' ...   (functions below)
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
T=/home/ejafarov/tem-dev/hg_t2; cd $T; mkdir -p an2/s2 out
B=${BINP:-$T/bins/binNL1}; A=/home/ejafarov/tem-dev/upmerge/bins/binM; H=$T/wt/tests/regression; S=src/p6a
D=$T/wt/config/hg_deposition_toolik_obrist2017.csv
export DEP_TVC=$T/wt/config/hg_deposition_tvc_geoschem.csv DEP_HPC=$T/wt/config/hg_deposition_hpc_geoschem.csv
export SRC_CS=${SRC_CS:-$T/cs/sites_d4}
L() { echo "- $(date -u '+%F %H:%M UTC') $* usedNL=$(python3 src/nloss/ledgerNL.py)" >> PROGRESS.md; }
cap() { u=$(python3 src/nloss/ledgerNL.py); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.30 else 1)" || { echo "STOP cap: used $u + $1"; L "NLOSS STOP cap before $2"; exit 9; }; }
P='"hg_spinup": 1, "hg_mehg": 1, "hg_t2": 1, "hg_t2_mehg_preset": 1'
mk() { local N=$1 X=$2; [ -d cs2/$N ] && { echo "exists $N"; exit 3; }
  python3 src/fconn/mk_fc.py $N "{\"hg_dep_file\": \"$D\", $P${X:+, $X}}" --ch4 > /dev/null || exit 3; }
cs() { python3 wt/tests/regression/run_case.py $B cs2/$1/$2 out/${1}_$2 > out/${1}_$2.log 2>&1; }
tk() { local N=$1 k=$2 t0=$(date +%s)
  (cd sites2/${N}_${k}_sp && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $B -f config.js -l fatal -p 0 -e 0 -s 15 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
  (cd sites2/${N}_${k}_tr && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $B -f config.js -l fatal -p 0 -e 0 -s 0 -t 75 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log)
  echo "WALL=$(( $(date +%s) - t0 ))" > out/${N}_tlk_${k}.time; }
# full variant: TVC + HPC + Toolik proxy + ch4 (4 processes)
var() { local N=$1 X=$2; cap 0.06 $N; mk $N "$X"
  cs $N TVC_Warming_nfeed & cs $N HPC_Warming_nfeed & tk $N proxy & tk $N ch4 & wait
  bash src/an2.sh $N > an2/sum_$N.txt 2>&1; python3 src/m2/an_m2.py $N > an2/s2/$N.json 2> an2/s2/$N.err
  L "run $N done ($X)"; }
idm() { python3 src/m5/cmp_m5.py $1 $2 > an2/s2/cmp_$1_$2.txt 2>&1; L "identity $1 vs $2: $(tail -n1 an2/s2/cmp_$1_$2.txt)"; }
reg() { cap $1 $3; bash $H/run_regression.sh -j 4 --no-repeat $A $B $2 $3 > $3.out 2>&1; L "identity $3 rc=$? $(grep RESULT $3.out | tail -1)"; }
one() { local d=$1; t0=$(date +%s)
  (cd $d && env -i PATH=/usr/bin:/bin HOME=/tmp LD_LIBRARY_PATH=$REG_LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LANG=C \
     $B -p 0 -e 0 -s 0 -t 0 -n 75 -f config/config.js -l disabled --no-output-cleanup < /dev/null > run.log 2>&1; echo "EXIT_CODE=$? SEC=$(( $(date +%s) - t0 ))" >> run.log); }
warm() { cap 0.03 W6_$1; for x in "${@:2}"; do set -- $1 $x; python3 $S/mk_w6c.py $1 $2 $3 >> out_W6.log 2>&1 || exit 3; one out/W6_$1_$2_$3 & done; wait; L "W6 $1 ${*:2} done"; }
LBL=$1; shift; L "NLOSS chain $LBL start (bin $(md5sum $B | cut -c1-8))"
for x in "$@"; do eval "$x"; done
python3 src/nloss/ledgerNL.py --append "chain $LBL" > /dev/null; L "NLOSS chain $LBL done"; echo NLDONE $LBL
