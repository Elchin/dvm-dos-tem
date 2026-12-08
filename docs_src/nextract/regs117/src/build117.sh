#!/bin/bash
# S117 part 1: RI-key parse move (patch117.py) on feat/n-ri-candidate; tree b117: compile Soil_Bgc.cpp + ModelData.cpp (-j1) from the branch,
# link binR117 (Cohort.o from b116b = branch Cohort.cpp, unchanged); suite relink + S117 test; standalone s108/s109/s110 rerun. Booked.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; WT=$N/wt; S=$T/src/init; W=$WT/docs_src/nextract/regs117
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
[ -e $N/b117 ] && { echo b117 exists; exit 1; }; [ -e $T/bins/binR117 ] && exit 1; ls $T/out/N2_T_R117_* >/dev/null 2>&1 && { echo times exist; exit 1; }
[ "$(git -C $WT rev-parse --abbrev-ref HEAD)" = feat/n-ri-candidate ] && [ "$(git -C $WT rev-parse --short HEAD)" = b434fcd3 ] || { echo branch/HEAD; exit 1; }
[ -z "$(git -C $WT status --porcelain --untracked-files=no)" ] || { echo dirty; exit 1; }
t0=$(date +%s.%N); mkdir -p $W/_aside/time $W/data $W/src $N/b117/obj $N/b117/tests/unit/obj $N/b117/tests/standalone
sed "s/R116/R117/g" $S/bk116.sh > $S/bk117.sh
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r117_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r117_$n.t").read().split()[-3:]; open("$T/out/N2_T_R117_B_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-12 $T/out/N2_T_R117_B_$n.time)"; return $rc; }
python3 $S/patch117.py $WT || exit 1
cp $S/test_rst_parse_s117.cpp $WT/tests/unit/; cp $S/patch117.py $S/build117.sh $S/test_rst_parse_s117.cpp $W/src/
bash $S/bk117.sh B prep $t0
cmp $WT/src/Cohort.cpp <(git -C $WT show b434fcd3:src/Cohort.cpp) && echo "Cohort.cpp unchanged since b434fcd3 (b116b obj)"
echo "Restart108/109/110 users: $(grep -l "Restart10[89].h\|Restart110.h" $WT/src/*.cpp | xargs -n1 basename | tr "\n" " ")"
cd $N/b117
step cc_Soil_Bgc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC $WT/src/Soil_Bgc.cpp -o obj/Soil_Bgc.o" || exit 1
step cc_ModelData bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC $WT/src/ModelData.cpp -o obj/ModelData.o" || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b116b/obj/Cohort.o $N/b117/obj/Soil_Bgc.o $N/b117/obj/ModelData.o $N/b87/obj/RestartData.o"
step link_bin bash -c "$CC -o $N/b117/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || exit 1
cp -n $N/b117/dvmdostem $T/bins/binR117 && md5sum $T/bins/binR117
for x in config parameters testing-data demo-data; do ln -s $N/b85/$x $N/b117/$x; done
cd $N/b117/tests/unit
step cc_t_test_rst_parse_s117 bash -c "cd $WT/tests/unit && $CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$WT/include test_rst_parse_s117.cpp -o $N/b117/tests/unit/obj/test_rst_parse_s117.o" || exit 1
NT="$(for f in test_sbdiag_s96 test_sinkbud2_s97 test_d2mgate_s98 test_frz98_s98 test_frz100_s100 test_b2w_s101 test_rst_s102; do printf "$N/b116/tests/unit/obj/$f.o "; done) $N/b116b/tests/unit/obj/test_rst_parse_s116.o obj/test_rst_parse_s117.o"
TO=$(ls $N/b85/tests/unit/obj/*.o | grep -v "/test_d2mgate_v5q.o$" | tr "\n" " ")
step link_suite bash -c "$CC -o dvmdostem_unittest $TO $N/b108/tests/unit/obj/test_d2mgate_v5q.o $NT $MO $NEW $LIBS" || exit 1
cp $WT/tests/unit/frzhold_unit_s100.nc.frzhold.txt $WT/tests/unit/rst_unit_s102.nc.thermal.txt .
step run_suite bash -c "timeout 120 ./dvmdostem_unittest > suite117.log 2>&1; echo rc=\$?; grep -a \"test cases:\|assertions:\" suite117.log; exit 0"
grep -a "ERROR" suite117.log | cut -d: -f1 | sort | uniq -c; cp suite117.log $W/data/
mkdir -p _aside; mv b2w_unit_s101.nc.b2warm.json rst_unit_bad_s102.thermal.txt config.js.s117test _aside/ 2>/dev/null; ls
cd $N/b117/tests/standalone; cp $WT/tests/standalone_nx/* .
for f in test_d2mcn_s108 test_d2mcn_s109 test_s110; do
  step cc_sa_$f bash -c "$CC -std=c++20 -Wall -Werror -I$WT/include $INC $f.cpp -o $f -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || { echo "SA COMPILE FAIL $f"; continue; }
  step run_sa_$f bash -c "./$f > $f.log 2>&1; rc=\$?; tail -1 $f.log; grep -a FAIL $f.log | head -3; exit \$rc"; done
cat test_*.log > $W/data/standalone117.log
cd $WT && git diff --stat | cat; echo BUILD117_DONE
