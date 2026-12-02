#!/bin/bash
# §94 item 2 (SINKBUD): build tree b94 (include = symlinks to b91/include + SinkBudget.h; src = wt Soil_Bgc.cpp / ModelData.cpp patched by patchW94.py).
# Compile 2 objects + unit test; link bins/binR94 = binR91 objects with Soil_Bgc.o / ModelData.o replaced (b85 objects - {Integrator, Cohort, ModelData,
# Soil_Bgc, RestartData, TEM} + b91 Integrator.o Cohort.o + b94 Soil_Bgc.o ModelData.o + b87 RestartData.o); unit suites. Books N2_T_R94_B_<step>.time. -j1.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b94 ] && { echo "b94 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R94_B_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r94_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r94_$n.t").read().split()[-3:]; open("$T/out/N2_T_R94_B_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R94_B_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b94/include $N/b94/obj $N/b94/src/_aside $N/b94/tests/unit
for f in $N/b91/include/*; do ln -s $(readlink -f $f) $N/b94/include/$(basename $f); done
cp $S/SinkBudget.h $N/b94/include/; cp $S/test_sink_budget_s94.cpp $N/b94/tests/unit/
for u in Soil_Bgc ModelData; do cp $N/wt/src/$u.cpp $N/b94/src/; done
cmp -s $N/b94/src/Soil_Bgc.cpp $N/b90/src/Soil_Bgc.cpp || { echo "wt Soil_Bgc != b90"; exit 1; }
cmp -s $N/b94/src/ModelData.cpp $N/b91/src/ModelData.cpp || { echo "wt ModelData != b91"; exit 1; }
python3 $S/patchW94.py $N/b94/src || exit 1
for u in Soil_Bgc ModelData; do mv $N/b94/src/$u.cpp $N/b94/src/_aside/$u.cpp.orig; mv $N/b94/src/$u.cpp.new $N/b94/src/$u.cpp; done
bash $S/bk94.sh B prep $t0
cd $N/b94 || exit 1
for u in Soil_Bgc ModelData; do
  step cc_$u bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$u.cpp -o obj/$u.o" || { echo FAILED_CC_$u; exit 1; }
done
step cc_test bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b94/include -I$N/b85/tests/unit tests/unit/test_sink_budget_s94.cpp -o obj/test_sink_budget_s94.o" || { echo FAILED_CCT; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b91/obj/Integrator.o $N/b91/obj/Cohort.o obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b94/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b94/dvmdostem $T/bins/binR94 && md5sum $T/bins/binR94
TO="$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ") $N/b85/tests/unit/obj83/test_winter_nmin.o $N/b85/tests/unit/obj85/test_n_rescale_mode.o $N/b87/obj/test_bnf_restart_warn.o $N/b90/obj/test_avln_perc_pool_s90.o $N/b91/obj/test_nleach_split_s91.o"
step link_unit bash -c "$CC -o $N/b94/utW94 obj/test_sink_budget_s94.o $TO $MO $NEW $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b85/tests/unit && $N/b94/utW94 -ts=sink_budget_s94,nleach_split_s91,avln_perc_pool_s90,rescale_mode_s85,winter_nmin_s83,leach_v5q,leachcurn_v5q,integrator,restart_carry,bnf_v5q,fixes_v5n,layern_v5q,root_n > $N/b94/ut94.log 2>&1; tail -4 $N/b94/ut94.log"
