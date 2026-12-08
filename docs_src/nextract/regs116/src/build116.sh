#!/bin/bash
# S116 steps 2/1: local branch feat/n-ri-candidate (off 1dc657fd, in nextract/wt); bring the binR110 code (b-tree sources b110/b96/b107/b102 + headers)
# into src/include/tests; F4/F5 parse moved into ModelData.cpp (patch116.py). Build tree b116: compile ModelData.cpp + Cohort.cpp (-j1) from the branch,
# link with the existing objects whose sources are byte-identical to the branch; full doctest suite (+ the b96-b102 doctest files + S116 test); standalone tests.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; WT=$N/wt; S=$T/src/init; W=$WT/docs_src/nextract/regs116
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
[ -e $N/b116 ] && { echo b116 exists; exit 1; }; [ -e $T/bins/binR116 ] && { echo binR116 exists; exit 1; }
ls $T/out/N2_T_R116_* >/dev/null 2>&1 && { echo times exist; exit 1; }
[ "$(git -C $WT rev-parse HEAD)" = 1dc657fd5a8aafb56b6191f10fc5e377f923f623 ] || { echo HEAD moved; exit 1; }
[ -z "$(git -C $WT status --porcelain --untracked-files=no)" ] || { echo dirty; exit 1; }
t0=$(date +%s.%N); mkdir -p $W/_aside/time $W/data $W/src $N/b116/obj $N/b116/tests/unit/obj $N/b116/tests/standalone
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r116_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r116_$n.t").read().split()[-3:]; open("$T/out/N2_T_R116_B_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-12 $T/out/N2_T_R116_B_$n.time)"; return $rc; }
git -C $WT switch -c feat/n-ri-candidate || exit 1
cp $N/b110/src/Soil_Bgc.cpp $N/b96/src/Integrator.cpp $N/b107/src/Cohort.cpp $N/b102/src/ModelData.cpp $WT/src/
for h in B2Warm101.h FrozenGate98.h FrozenRel100.h Restart102.h Restart103.h Restart104.h Restart105.h Restart107.h Restart108.h Restart109.h Restart110.h SinkBudget.h SinkBudget2.h SinkBudgetDiag.h; do cp $(readlink -f $N/b110/include/$h) $WT/include/$h; done
cp $N/b108/tests/unit/test_d2mgate_v5q.cpp $WT/tests/unit/
for f in b96/tests/unit/test_sbdiag_s96.cpp b97/tests/unit/test_sinkbud2_s97.cpp b98/tests/unit/test_d2mgate_s98.cpp b98/tests/unit/test_frz98_s98.cpp b100/tests/unit/test_frz100_s100.cpp b101/tests/unit/test_b2w_s101.cpp b102/tests/unit/test_rst_s102.cpp; do cp $N/$f $WT/tests/unit/; done
for f in b100/tests/unit/frzhold_unit_s100.nc.frzhold.txt b101/tests/unit/b2w_unit_s101.nc.b2warm.json b102/tests/unit/rst_unit_bad_s102.thermal.txt b102/tests/unit/rst_unit_s102.nc.thermal.txt; do cp $N/$f $WT/tests/unit/; done
mkdir -p $WT/tests/standalone_nx
for f in b103/tests/unit/*.cpp b103/tests/unit/*.txt b104/tests/unit/test_rst_s104.cpp b105/tests/unit/test_rst_s105.cpp b107/tests/unit/test_rst_s107.cpp b108/tests/unit/test_d2mcn_s108.cpp b109/tests/unit/test_d2mcn_s109.cpp b109/tests/unit/t109_refs.txt b110/tests/unit/test_s110.cpp; do cp $N/$f $WT/tests/standalone_nx/; done
cp $S/test_rst_parse_s116.cpp $WT/tests/unit/
python3 $S/patch116.py $WT || exit 1
cp $S/patch116.py $S/build116.sh $S/test_rst_parse_s116.cpp $W/src/
bash $S/bk116.sh B prep $t0
echo "== source identity (branch vs the objects linked)"
ok=1; cmp $WT/src/Soil_Bgc.cpp $N/b110/src/Soil_Bgc.cpp || ok=0; cmp $WT/src/Integrator.cpp $N/b96/src/Integrator.cpp || ok=0; cmp $WT/src/RestartData.cpp $N/b87/src/RestartData.cpp || ok=0
for f in $WT/src/*.cpp; do b=$(basename $f); case $b in Soil_Bgc.cpp|Integrator.cpp|RestartData.cpp|Cohort.cpp|ModelData.cpp) continue;; esac; cmp -s $f $N/b85/src/$b || { echo "SRC DIFF $b"; ok=0; }; done
for f in $WT/include/*.h; do b=$(basename $f); [ -e $N/b110/include/$b ] || { echo "branch header not in b110: $b"; continue; }; cmp -s $f $(readlink -f $N/b110/include/$b) || echo "HDR differs from b110: $b"; done
echo SRC_OK=$ok; [ $ok = 1 ] || exit 1
cd $N/b116
step cc_ModelData bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC $WT/src/ModelData.cpp -o obj/ModelData.o" || exit 1
step cc_Cohort bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC $WT/src/Cohort.cpp -o obj/Cohort.o" || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b116/obj/Cohort.o $N/b110/obj/Soil_Bgc.o $N/b116/obj/ModelData.o $N/b87/obj/RestartData.o"
step link_bin bash -c "$CC -o $N/b116/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || exit 1
cp -n $N/b116/dvmdostem $T/bins/binR116 && md5sum $T/bins/binR116 $T/bins/binR110
for x in config parameters testing-data demo-data; do ln -s $N/b85/$x $N/b116/$x; done
cd $N/b116/tests/unit
NT=""; for f in test_sbdiag_s96 test_sinkbud2_s97 test_d2mgate_s98 test_frz98_s98 test_frz100_s100 test_b2w_s101 test_rst_s102 test_rst_parse_s116; do
  step cc_t_$f bash -c "cd $WT/tests/unit && $CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$WT/include $f.cpp -o $N/b116/tests/unit/obj/$f.o" || exit 1; NT="$NT obj/$f.o"; done
TO=$(ls $N/b85/tests/unit/obj/*.o | grep -v "/test_d2mgate_v5q.o$" | tr "\n" " ")
step link_suite bash -c "$CC -o dvmdostem_unittest $TO $N/b108/tests/unit/obj/test_d2mgate_v5q.o $NT $MO $NEW $LIBS" || exit 1
cp $WT/tests/unit/*.txt $WT/tests/unit/*.json . 2>/dev/null
step run_suite bash -c "timeout 120 ./dvmdostem_unittest > suite116.log 2>&1; echo rc=\$?; grep -a \"test cases:\|assertions:\" suite116.log; exit 0"
grep -a -B2 -A6 "ERROR\|FAILED" suite116.log | grep -a "TEST CASE\|ERROR" | sort | uniq -c | head -20
cp suite116.log $W/data/
cd $N/b116/tests/standalone; cp $WT/tests/standalone_nx/* .
for f in test_rst_s103 test_rst_s104 test_rst_s105 test_rst_s107 test_d2mcn_s108 test_d2mcn_s109 test_s110; do
  step cc_sa_$f bash -c "$CC -std=c++20 -Wall -Werror -I$WT/include $INC $f.cpp -o $f -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || { echo "SA COMPILE FAIL $f"; continue; }
  step run_sa_$f bash -c "./$f > $f.log 2>&1; rc=\$?; tail -1 $f.log; exit \$rc"; done
cat *.log > $W/data/standalone116.log
cd $WT && git status --short | head -40 && git diff --stat | tail -3
echo BUILD116_DONE
