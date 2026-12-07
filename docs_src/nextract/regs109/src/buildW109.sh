#!/bin/bash
# S109: tree b109 = b108 Soil_Bgc.cpp + patchW109.py; Cohort.o b107. Standalone test only (full suite not rerun: only the opt-in d2m path changed).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=$N/wt/docs_src/nextract/regs109; S=$T/src/init
[ -e $N/b109 ] && { echo exists; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"; mkdir -p $W/_aside/time
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r109c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r109c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R109_C_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-10 $T/out/N2_T_R109_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b109/include $N/b109/obj $N/b109/src/_aside $N/b109/tests/unit
for f in $N/b108/include/*.h; do ln -s $(readlink -f $f) $N/b109/include/$(basename $f); done
cp $S/Restart109.h $N/b109/include/; cp $N/b108/src/Soil_Bgc.cpp $N/b109/src/; cp $S/test_d2mcn_s109.cpp $N/b109/tests/unit/
python3 $S/patchW109.py $N/b109/src || exit 1
mv $N/b109/src/Soil_Bgc.cpp $N/b109/src/_aside/Soil_Bgc.cpp.orig; mv $N/b109/src/Soil_Bgc.cpp.new $N/b109/src/Soil_Bgc.cpp
bash $S/bk109.sh C prep $t0; cd $N/b109 || exit 1
step cc_Soil_Bgc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Soil_Bgc.cpp -o obj/Soil_Bgc.o" || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b107/obj/Cohort.o obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b109/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || exit 1
cp -n $N/b109/dvmdostem $T/bins/binR109 && md5sum $T/bins/binR109
cd $N/b109/tests/unit
step cc_t109 bash -c "$CC -std=c++20 -Wall -Werror -I$N/b109/include $INC test_d2mcn_s109.cpp -o utR109 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || exit 1
step run_t109 bash -c "./utR109 > ut109.log 2>&1; rc=\$?; cat ut109.log; exit \$rc"
