#!/bin/bash
# §103 (S103): build tree b103 = b102 Cohort.cpp patched by patchW103.py (F3, THERMAL2 sidecar); everything else from the binR102 link set
# (b102 ModelData.o: the switch parse is unchanged, F3 rides on restart_thermal_memory 1). Books N2_T_R103_C_<step>.time. -j1.
# Unit test: standalone test_rst_s103 (header-only, no model objects; the full suite is not relinked to stay inside the item-1 cap 0.004:
# the Cohort change is restart-path only behind the default-off switch; switch-off identity is checked by a run).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b103 ] && { echo "b103 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
mkdir -p $T/tmp103
step() { n=$1; shift; test -e $T/out/N2_T_R103_C_$n.time && { echo "time file $n exists"; exit 1; }
  test -e $T/tmp103/r103c_$n.t && { echo "tmp exists $n"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $T/tmp103/r103c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$T/tmp103/r103c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R103_C_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R103_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b103/include $N/b103/obj $N/b103/src/_aside $N/b103/tests/unit
for f in $N/b102/include/*; do ln -s $(readlink -f $f) $N/b103/include/$(basename $f); done
cp $S/Restart103.h $N/b103/include/; cp $S/test_rst_s103.cpp $N/b103/tests/unit/
cp $N/b102/src/Cohort.cpp $N/b103/src/
python3 $S/patchW103.py $N/b103/src || exit 1
mv $N/b103/src/Cohort.cpp $N/b103/src/_aside/Cohort.cpp.orig; mv $N/b103/src/Cohort.cpp.new $N/b103/src/Cohort.cpp
bash $S/bk103.sh C prep $t0
cd $N/b103 || exit 1
step cc_Cohort bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Cohort.cpp -o obj/Cohort.o" || { echo FAILED_CC; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o $N/b100/obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b103/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b103/dvmdostem $T/bins/binR103 && md5sum $T/bins/binR103
step cc_test bash -c "$CC -std=c++20 -Wall -Werror -I$N/b103/include tests/unit/test_rst_s103.cpp -o $N/b103/utR103" || { echo FAILED_CCT; exit 1; }
step run_unit bash -c "$N/b103/utR103 $N/b103/tests/unit > $N/b103/ut103.log 2>&1; rc=\$?; cat $N/b103/ut103.log; exit \$rc"
