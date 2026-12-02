#!/bin/bash
# §104 (S104): build tree b104 = b103 Cohort.cpp patched by patchW104.py (F4). ModelData.o reused from b102
# (the new switch is parsed in Cohort from config.js). Books N2_T_R104_C_<step>.time. -j1.
# Unit test: standalone test_rst_s104 only. The full Boost suite is not relinked (would not fit the 0.004 cap).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=~/tem-dev/nextract/wt/docs_src/nextract/regs104; S=$T/src/init
[ -e $N/b104 ] && { echo "b104 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
mkdir -p $W/_aside/time $W/src $W/data
step() { n=$1; shift; test -e $T/out/N2_T_R104_C_$n.time && { echo "time file $n exists"; exit 1; }
  test -e $W/_aside/time/r104c_$n.t && { echo "tmp exists $n"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r104c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r104c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R104_C_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R104_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b104/include $N/b104/obj $N/b104/src/_aside $N/b104/tests/unit
for f in $N/b103/include/*; do ln -s $(readlink -f $f) $N/b104/include/$(basename $f); done
cp $S/Restart104.h $N/b104/include/; cp $S/test_rst_s104.cpp $N/b104/tests/unit/
cp $N/b103/src/Cohort.cpp $N/b104/src/
python3 $S/patchW104.py $N/b104/src || exit 1
mv $N/b104/src/Cohort.cpp $N/b104/src/_aside/Cohort.cpp.orig; mv $N/b104/src/Cohort.cpp.new $N/b104/src/Cohort.cpp
bash $S/bk104.sh C prep $t0
cd $N/b104 || exit 1
step cc_Cohort bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Cohort.cpp -o obj/Cohort.o" || { echo FAILED_CC; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o $N/b100/obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b104/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b104/dvmdostem $T/bins/binR104 && md5sum $T/bins/binR104
step cc_test bash -c "$CC -std=c++20 -Wall -Werror -I$N/b104/include $INC tests/unit/test_rst_s104.cpp -o $N/b104/utR104 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || { echo FAILED_CCT; exit 1; }
step run_unit bash -c "$N/b104/utR104 > $N/b104/ut104.log 2>&1; rc=\$?; cat $N/b104/ut104.log; exit \$rc"
