#!/bin/bash
# S108: tree b108 = b100 Soil_Bgc.cpp + patchW108.py (d2m_transfer_cn); Cohort.o from b107; suite relinked with the fixed d2mgate test. -j1.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=$N/wt/docs_src/nextract/regs108; S=$T/src/init
[ -e $N/b108 ] && { echo "b108 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
mkdir -p $W/_aside/time
step() { n=$1; shift; test -e $T/out/N2_T_R108_C_$n.time && { echo "time $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r108c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r108c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R108_C_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-10 $T/out/N2_T_R108_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b108/include $N/b108/obj $N/b108/src/_aside $N/b108/tests/unit/obj
for f in $N/b107/include/*; do ln -s $(readlink -f $f) $N/b108/include/$(basename $f); done
cp $S/Restart108.h $N/b108/include/; cp $N/b100/src/Soil_Bgc.cpp $N/b108/src/
for f in doctest.h test_access.h test_helpers.h nc_fixtures.h; do ln -s $N/b85/tests/unit/$f $N/b108/tests/unit/$f; done
cp $N/b85/tests/unit/test_d2mgate_v5q.cpp $N/b108/tests/unit/; cp $S/test_d2mcn_s108.cpp $N/b108/tests/unit/
python3 $S/patchW108.py $N/b108/src $N/b108/tests/unit || exit 1
mv $N/b108/src/Soil_Bgc.cpp $N/b108/src/_aside/Soil_Bgc.cpp.orig; mv $N/b108/src/Soil_Bgc.cpp.new $N/b108/src/Soil_Bgc.cpp
mkdir -p $N/b108/tests/unit/_aside; mv $N/b108/tests/unit/test_d2mgate_v5q.cpp $N/b108/tests/unit/_aside/; mv $N/b108/tests/unit/test_d2mgate_v5q.cpp.new $N/b108/tests/unit/test_d2mgate_v5q.cpp
for dd in parameters config demo-data testing-data external; do [ -e $N/b85/$dd ] && ln -s $N/b85/$dd $N/b108/$dd; done
bash $S/bk108.sh C prep $t0; cd $N/b108 || exit 1
step cc_Soil_Bgc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Soil_Bgc.cpp -o obj/Soil_Bgc.o" || { echo FAILED_CC; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b107/obj/Cohort.o obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b108/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || exit 1
cp -n $N/b108/dvmdostem $T/bins/binR108 && md5sum $T/bins/binR108
step cc_t108 bash -c "$CC -std=c++20 -Wall -Werror -I$N/b108/include $INC tests/unit/test_d2mcn_s108.cpp -o $N/b108/utR108 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || exit 1
step run_t108 bash -c "$N/b108/utR108 > $N/b108/ut108.log 2>&1; rc=\$?; cat $N/b108/ut108.log; exit \$rc"
cd $N/b108/tests/unit
step cc_gatetest bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I../../include test_d2mgate_v5q.cpp -o obj/test_d2mgate_v5q.o" || exit 1
TO=$(ls $N/b85/tests/unit/obj/*.o | grep -v "/test_d2mgate_v5q.o$" | tr "\n" " ")
step link_suite bash -c "$CC -o dvmdostem_unittest $TO obj/test_d2mgate_v5q.o $MO $(echo $NEW | sed s#obj/Soil_Bgc.o#$N/b108/obj/Soil_Bgc.o#) $LIBS" || exit 1
step run_suite bash -c "timeout 40 ./dvmdostem_unittest > suite108.log 2>&1; rc=\$?; grep -a \"test cases:\|assertions:\" suite108.log; grep -a -A2 \"^TEST CASE\" suite108.log | grep -a TEST | grep -v xfail | head -3; exit 0"
