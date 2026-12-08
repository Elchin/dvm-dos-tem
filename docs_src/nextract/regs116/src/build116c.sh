#!/bin/bash
# S116b: tree b116b = branch after patch116b.py (S107 parse also in ModelData). Compiles ModelData.cpp + Cohort.cpp (-j1), links binR116b, relinks + runs the suite (S116 test recompiled).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; WT=$N/wt; S=$T/src/init; W=$WT/docs_src/nextract/regs116
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
[ -e $N/b116b ] && { echo b116b exists; exit 1; }; [ -e $T/bins/binR116b ] && { echo binR116b exists; exit 1; }
[ "$(git -C $WT rev-parse --abbrev-ref HEAD)" = feat/n-ri-candidate ] || { echo wrong branch; exit 1; }
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r116_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r116_$n.t").read().split()[-3:]; open("$T/out/N2_T_R116_B_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-12 $T/out/N2_T_R116_B_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b116b/obj $N/b116b/tests/unit/obj
python3 $S/patch116b.py $WT || exit 1
mkdir -p $W/_aside/src_v1; mv $W/src/test_rst_parse_s116.cpp $W/_aside/src_v1/; cp $S/test_rst_parse_s116.cpp $WT/tests/unit/test_rst_parse_s116.cpp
cp $S/patch116b.py $S/build116c.sh $S/test_rst_parse_s116.cpp $W/src/; bash $S/bk116.sh B prep2 $t0
cd $N/b116b
step cc2_ModelData bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC $WT/src/ModelData.cpp -o obj/ModelData.o" || exit 1
step cc2_Cohort bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC $WT/src/Cohort.cpp -o obj/Cohort.o" || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b116b/obj/Cohort.o $N/b110/obj/Soil_Bgc.o $N/b116b/obj/ModelData.o $N/b87/obj/RestartData.o"
cmp $WT/src/Soil_Bgc.cpp $N/b110/src/Soil_Bgc.cpp && grep -L "Restart107.h" $WT/src/Soil_Bgc.cpp >/dev/null && echo "Soil_Bgc unchanged; Restart107.h users: $(grep -l Restart107.h $WT/src/*.cpp | xargs -n1 basename | tr "\n" " ")"
step link2_bin bash -c "$CC -o $N/b116b/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || exit 1
cp -n $N/b116b/dvmdostem $T/bins/binR116b && md5sum $T/bins/binR116b
for x in config parameters testing-data demo-data; do ln -s $N/b85/$x $N/b116b/$x; done
cd $N/b116b/tests/unit
step cc2_t_test_rst_parse_s116 bash -c "cd $WT/tests/unit && $CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$WT/include test_rst_parse_s116.cpp -o $N/b116b/tests/unit/obj/test_rst_parse_s116.o" || exit 1
NT="$(for f in test_sbdiag_s96 test_sinkbud2_s97 test_d2mgate_s98 test_frz98_s98 test_frz100_s100 test_b2w_s101 test_rst_s102; do printf "$N/b116/tests/unit/obj/$f.o "; done) obj/test_rst_parse_s116.o"
TO=$(ls $N/b85/tests/unit/obj/*.o | grep -v "/test_d2mgate_v5q.o$" | tr "\n" " ")
step link2_suite bash -c "$CC -o dvmdostem_unittest $TO $N/b108/tests/unit/obj/test_d2mgate_v5q.o $NT $MO $NEW $LIBS" || exit 1
cp $WT/tests/unit/frzhold_unit_s100.nc.frzhold.txt $WT/tests/unit/rst_unit_s102.nc.thermal.txt .
step run2_suite bash -c "timeout 120 ./dvmdostem_unittest > suite116b.log 2>&1; echo rc=\$?; grep -a \"test cases:\|assertions:\" suite116b.log; exit 0"
grep -a "ERROR" suite116b.log | cut -d: -f1 | sort | uniq -c; cp suite116b.log $W/data/
mkdir -p _aside; mv b2w_unit_s101.nc.b2warm.json rst_unit_bad_s102.thermal.txt _aside/ 2>/dev/null
echo BUILD116C_DONE
