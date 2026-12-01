#!/bin/bash
# §91 item 4 (T4 output NLSPLIT): build tree b91 (include = symlinks to b90/include + NLeachSplit.h; src = wt Integrator.cpp / Cohort.cpp / ModelData.cpp
# patched by patchW91.py). Compile 3 objects + unit test; link bins/binR91 = b85 objects - {Integrator, Cohort, ModelData, Soil_Bgc, RestartData} + b91 objects
# + b90 Soil_Bgc.o + b87 RestartData.o; unit suites. Books N2_T_R91_T4_<step>.time (user+sys CPU s). -j1.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b91 ] && { echo "b91 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R91_T4_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r91_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r91_$n.t").read().split()[-3:]; open("$T/out/N2_T_R91_T4_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R91_T4_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b91/include $N/b91/obj $N/b91/src/_aside $N/b91/tests/unit
for f in $N/b90/include/*; do ln -s $f $N/b91/include/$(basename $f); done
cp $S/NLeachSplit.h $N/b91/include/; cp $S/test_nleach_split_s91.cpp $N/b91/tests/unit/
for u in Integrator Cohort ModelData; do cp $N/wt/src/$u.cpp $N/b91/src/; done
cmp -s $N/b91/src/ModelData.cpp $N/b90/src/ModelData.cpp || { echo "wt ModelData != b90"; exit 1; }
python3 $S/patchW91.py $N/b91/src || exit 1
for u in Integrator Cohort ModelData; do mv $N/b91/src/$u.cpp $N/b91/src/_aside/$u.cpp.orig; mv $N/b91/src/$u.cpp.new $N/b91/src/$u.cpp; done
bash $S/bk91.sh T4 prep $t0
cd $N/b91 || exit 1
for u in Integrator Cohort ModelData; do
  step cc_$u bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$u.cpp -o obj/$u.o" || { echo FAILED_CC_$u; exit 1; }
done
step cc_test bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b91/include -I$N/b85/tests/unit tests/unit/test_nleach_split_s91.cpp -o obj/test_nleach_split_s91.o" || { echo FAILED_CCT; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="obj/Integrator.o obj/Cohort.o obj/ModelData.o $N/b90/obj/Soil_Bgc.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b91/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b91/dvmdostem $T/bins/binR91 && md5sum $T/bins/binR91
TO="$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ") $N/b85/tests/unit/obj83/test_winter_nmin.o $N/b85/tests/unit/obj85/test_n_rescale_mode.o $N/b87/obj/test_bnf_restart_warn.o $N/b90/obj/test_avln_perc_pool_s90.o"
step link_unit bash -c "$CC -o $N/b91/utW91 obj/test_nleach_split_s91.o $TO $MO $NEW $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b85/tests/unit && $N/b91/utW91 -ts=nleach_split_s91,avln_perc_pool_s90,rescale_mode_s85,winter_nmin_s83,leach_v5q,leachcurn_v5q,integrator,restart_carry,bnf_v5q,fixes_v5n,layern_v5q,root_n > $N/b91/ut91.log 2>&1; tail -4 $N/b91/ut91.log"
