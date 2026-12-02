#!/bin/bash
# §97 items 3+4 (SINKBUD2): build tree b97 = b96 Soil_Bgc/ModelData/Cohort patched by patchW97.py + b96 Integrator.o (unchanged); books N2_T_R97_C_<step>.time. -j1.
# Compile 3 objects + unit test; link bins/binR97 = b85 objects - {Integrator, Cohort, ModelData, Soil_Bgc, RestartData, TEM} + b97 3 objects + b96 Integrator.o + b87 RestartData.o; unit suites.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b97 ] && { echo "b97 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R97_C_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r97_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r97_$n.t").read().split()[-3:]; open("$T/out/N2_T_R97_C_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R97_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b97/include $N/b97/obj $N/b97/src/_aside $N/b97/tests/unit
for f in $N/b96/include/*; do ln -s $(readlink -f $f) $N/b97/include/$(basename $f); done
cp $S/SinkBudget2.h $N/b97/include/; cp $S/test_sinkbud2_s97.cpp $N/b97/tests/unit/
for u in Soil_Bgc ModelData Cohort; do cp $N/b96/src/$u.cpp $N/b97/src/; done
python3 $S/patchW97.py $N/b97/src || exit 1
for u in Soil_Bgc ModelData Cohort; do mv $N/b97/src/$u.cpp $N/b97/src/_aside/$u.cpp.orig; mv $N/b97/src/$u.cpp.new $N/b97/src/$u.cpp; done
bash $S/bk97.sh C prep $t0
cd $N/b97 || exit 1
for u in Soil_Bgc ModelData Cohort; do
  step cc_$u bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$u.cpp -o obj/$u.o" || { echo FAILED_CC_$u; exit 1; }
done
step cc_test bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b97/include -I$N/b85/tests/unit tests/unit/test_sinkbud2_s97.cpp -o obj/test_sinkbud2_s97.o" || { echo FAILED_CCT; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b97/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b97/dvmdostem $T/bins/binR97 && md5sum $T/bins/binR97
TO="$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ") $N/b85/tests/unit/obj83/test_winter_nmin.o $N/b85/tests/unit/obj85/test_n_rescale_mode.o $N/b87/obj/test_bnf_restart_warn.o $N/b90/obj/test_avln_perc_pool_s90.o $N/b91/obj/test_nleach_split_s91.o"
step link_unit bash -c "$CC -o $N/b97/utW97 obj/test_sinkbud2_s97.o $N/b96/obj/test_sbdiag_s96.o $N/b94/obj/test_sink_budget_s94.o $TO $MO $NEW $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b85/tests/unit && $N/b97/utW97 -ts=sinkbud2_s97,sbdiag_s96,sink_budget_s94,nleach_split_s91,avln_perc_pool_s90,rescale_mode_s85,winter_nmin_s83,leach_v5q,leachcurn_v5q,integrator,restart_carry,bnf_v5q,fixes_v5n,layern_v5q,root_n > $N/b97/ut97.log 2>&1; tail -4 $N/b97/ut97.log"
