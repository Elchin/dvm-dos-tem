#!/bin/bash
# §90: build tree b90 (include = symlinks to b85/include + b87 BnfRestartWarn.h + FnlossSplit.h, AvlnPerc.h, AvlnPool.h; src = wt Soil_Bgc.cpp /
# ModelData.cpp patched by patchW90.py; b85 objects untouched). Compile Soil_Bgc.o, ModelData.o, the new unit test; link bins/binR90 (b85 objects
# - Soil_Bgc/ModelData/RestartData + new + b87 RestartData.o) and utW90; run the unit suites. Books N2_T_R90_W_<step>.time (user+sys CPU s). -j1.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b90 ] && { echo "b90 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R90_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r90_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r90_$n.t").read().split()[-3:]; open("$T/out/N2_T_R90_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R90_W_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b90/include $N/b90/obj $N/b90/src $N/b90/tests/unit
for f in $N/b85/include/*; do ln -s $f $N/b90/include/$(basename $f); done
cp $N/b87/include/BnfRestartWarn.h $N/b90/include/BnfRestartWarn.h
for h in FnlossSplit.h AvlnPerc.h AvlnPool.h; do cp $S/$h $N/b90/include/$h; done
cp $S/test_avln_perc_pool_s90.cpp $N/b90/tests/unit/
cp $N/wt/src/Soil_Bgc.cpp $N/wt/src/ModelData.cpp $N/b90/src/
cmp -s $N/b90/src/Soil_Bgc.cpp $N/b85/src/Soil_Bgc.cpp && cmp -s $N/b90/src/ModelData.cpp $N/b85/src/ModelData.cpp || { echo "wt src != b85 src"; exit 1; }
python3 $S/patchW90.py $N/b90/src || exit 1
mkdir -p $N/b90/src/_aside; mv $N/b90/src/Soil_Bgc.cpp $N/b90/src/_aside/Soil_Bgc.cpp.orig; mv $N/b90/src/ModelData.cpp $N/b90/src/_aside/ModelData.cpp.orig
mv $N/b90/src/Soil_Bgc.cpp.new $N/b90/src/Soil_Bgc.cpp; mv $N/b90/src/ModelData.cpp.new $N/b90/src/ModelData.cpp
bash $S/bk90.sh W prep $t0
cd $N/b90 || exit 1
for u in Soil_Bgc ModelData; do
  step cc_$u bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$u.cpp -o obj/$u.o" || { echo FAILED_CC_$u; exit 1; }
done
step cc_test bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b90/include -I$N/b85/tests/unit tests/unit/test_avln_perc_pool_s90.cpp -o obj/test_avln_perc_pool_s90.o" || { echo FAILED_CCT; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" | tr "\n" " ")
NEW="obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b90/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b90/dvmdostem $T/bins/binR90 && md5sum $T/bins/binR90
TO=$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ")
step link_unit bash -c "$CC -o $N/b90/utW90 obj/test_avln_perc_pool_s90.o $TO $MO $NEW $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b90 && ./utW90 -ts=avln_perc_pool_s90,rescale_mode_s85 > $N/b90/ut90.log 2>&1; tail -6 $N/b90/ut90.log"
