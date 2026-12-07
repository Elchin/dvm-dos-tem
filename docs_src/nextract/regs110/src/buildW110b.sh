#!/bin/bash
# S110: tree b110 = b109 Soil_Bgc.cpp (W109) + patchW110.py; Restart109.h -> v109c (guard default 1.20); Restart110.h. Standalone test only.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=$N/wt/docs_src/nextract/regs110; S=$T/src/init
[ -e $N/b110 ] && { echo exists; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"; mkdir -p $W/_aside/time
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r110c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r110c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R110_C_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-10 $T/out/N2_T_R110_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b110/include $N/b110/obj $N/b110/src/_aside $N/b110/tests/unit
for f in $N/b109/include/*; do b=$(basename $f); [ -d $f ] && continue; [ "$b" = Restart109.h ] && continue; ln -s $(readlink -f $f) $N/b110/include/$b; done
cp $S/Restart109c.h $N/b110/include/Restart109.h; cp $S/Restart110.h $N/b110/include/; cp $N/b109/src/Soil_Bgc.cpp $N/b110/src/; cp $S/test_s110.cpp $N/b110/tests/unit/
python3 $S/patchW110.py $N/b110/src || exit 1
mv $N/b110/src/Soil_Bgc.cpp $N/b110/src/_aside/Soil_Bgc.cpp.orig; mv $N/b110/src/Soil_Bgc.cpp.new $N/b110/src/Soil_Bgc.cpp
bash $S/bk110.sh C prep $t0; cd $N/b110 || exit 1
step cc_Soil_Bgc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Soil_Bgc.cpp -o obj/Soil_Bgc.o" || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b107/obj/Cohort.o obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b110/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || exit 1
cp -n $N/b110/dvmdostem $T/bins/binR110 && md5sum $T/bins/binR110
cd $N/b110/tests/unit
step cc_t110 bash -c "$CC -std=c++20 -Wall -Werror -I$N/b110/include $INC test_s110.cpp -o utR110 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || exit 1
step run_t110 bash -c "./utR110 > ut110.log 2>&1; rc=\$?; cat ut110.log; exit \$rc"
