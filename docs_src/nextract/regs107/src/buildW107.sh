#!/bin/bash
# §107 (S107): build tree b107 = b105 Cohort.cpp patched by patchW107.py (6c debug-log gate). ModelData.o reused from b102
# (the new switch is parsed in Cohort from config.js). Books N2_T_R107_C_<step>.time. -j1.
# Unit test: standalone test_rst_s107 only. The full Boost suite is not relinked (would not fit the 0.004 cap).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=~/tem-dev/nextract/wt/docs_src/nextract/regs107; S=$T/src/init
[ -e $N/b107 ] && { echo "b107 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
mkdir -p $W/_aside/time $W/src $W/data
step() { n=$1; shift; test -e $T/out/N2_T_R107_C_$n.time && { echo "time file $n exists"; exit 1; }
  test -e $W/_aside/time/r107c_$n.t && { echo "tmp exists $n"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r107c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r107c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R107_C_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R107_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b107/include $N/b107/obj $N/b107/src/_aside $N/b107/tests/unit
for f in $N/b105/include/*; do ln -s $(readlink -f $f) $N/b107/include/$(basename $f); done
cp $S/Restart107.h $N/b107/include/; cp $S/test_rst_s107.cpp $N/b107/tests/unit/
cp $N/b105/src/Cohort.cpp $N/b107/src/
python3 $S/patchW107.py $N/b107/src || exit 1
mv $N/b107/src/Cohort.cpp $N/b107/src/_aside/Cohort.cpp.orig; mv $N/b107/src/Cohort.cpp.new $N/b107/src/Cohort.cpp
bash $S/bk107.sh C prep $t0
cd $N/b107 || exit 1
step cc_Cohort bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Cohort.cpp -o obj/Cohort.o" || { echo FAILED_CC; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o $N/b100/obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b107/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b107/dvmdostem $T/bins/binR107 && md5sum $T/bins/binR107
step cc_test bash -c "$CC -std=c++20 -Wall -Werror -I$N/b107/include $INC tests/unit/test_rst_s107.cpp -o $N/b107/utR107 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || { echo FAILED_CCT; exit 1; }
step run_unit bash -c "$N/b107/utR107 > $N/b107/ut107.log 2>&1; rc=\$?; cat $N/b107/ut107.log; exit \$rc"
# S107 6a: relink the full doctest/Boost unit suite (existing b85 test objects, built against the unchanged b85 core headers)
# against the current model object set (b107 link set minus TEM.o), and run it in the b107 tree (timeout 40 s).
for dd in parameters config demo-data testing-data; do [ -e $N/b85/$dd ] && ln -s $N/b85/$dd $N/b107/$dd; done
TO=$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ")
step link_suite bash -c "$CC -o $N/b107/tests/unit/dvmdostem_unittest $TO $MO $NEW $LIBS" || { echo FAILED_LINK_SUITE; exit 1; }
cd $N/b107/tests/unit || exit 1
step run_suite bash -c "timeout 40 ./dvmdostem_unittest > suite107.log 2>&1; rc=\$?; tail -6 suite107.log; exit \$rc"
