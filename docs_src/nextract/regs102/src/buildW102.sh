#!/bin/bash
# §102 (S102): build tree b102 = b101 ModelData/Cohort patched by patchW102.py (Soil_Bgc.o from b100) + b96 Integrator.o (unchanged); books N2_T_R102_C_<step>.time. -j1.
# Link bins/binR102 = b85 objects - {Integrator, Cohort, ModelData, Soil_Bgc, RestartData, TEM} + b102 Cohort/ModelData + b100 Soil_Bgc.o + b96 Integrator.o + b87 RestartData.o.
# Tests: test_rst_s102.cpp (+ all section-101/100/98 test objects; the b85 test_d2mgate_v5q.o stays out).
# The b101 suite b2w_s101 is linked but not run: its guard test expects no sidecar in b101/tests/unit, which its own §101 run created.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b102 ] && { echo "b102 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
mkdir -p $T/tmp102
step() { n=$1; shift; test -e $T/out/N2_T_R102_C_$n.time && { echo "time file $n exists"; exit 1; }
  test -e $T/tmp102/r102c_$n.t && { echo "tmp exists $n"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $T/tmp102/r102c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$T/tmp102/r102c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R102_C_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R102_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b102/include $N/b102/obj $N/b102/src/_aside $N/b102/tests/unit
for f in $N/b101/include/*; do ln -s $(readlink -f $f) $N/b102/include/$(basename $f); done
cp $S/Restart102.h $N/b102/include/; cp $S/test_rst_s102.cpp $N/b102/tests/unit/
for u in ModelData Cohort; do cp $N/b101/src/$u.cpp $N/b102/src/; done
python3 $S/patchW102.py $N/b102/src || exit 1
for u in ModelData Cohort; do mv $N/b102/src/$u.cpp $N/b102/src/_aside/$u.cpp.orig; mv $N/b102/src/$u.cpp.new $N/b102/src/$u.cpp; done
bash $S/bk102.sh C prep $t0
cd $N/b102 || exit 1
for u in ModelData Cohort; do
  step cc_$u bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$u.cpp -o obj/$u.o" || { echo FAILED_CC_$u; exit 1; }
done
for x in rst_s102; do
  step cc_test_$x bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -DS102_TESTDIR=\\\"$N/b102/tests/unit\\\" -Wno-deprecated-declarations $INC -I$N/b102/include -I$N/b85/tests/unit tests/unit/test_$x.cpp -o obj/test_$x.o" || { echo FAILED_CCT_$x; exit 1; }
done
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o $N/b100/obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b102/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b102/dvmdostem $T/bins/binR102 && md5sum $T/bins/binR102
TO="$(ls $N/b85/tests/unit/obj/*.o | grep -v '/test_d2mgate_v5q.o$' | tr "\n" " ") $N/b85/tests/unit/obj83/test_winter_nmin.o $N/b85/tests/unit/obj85/test_n_rescale_mode.o $N/b87/obj/test_bnf_restart_warn.o $N/b90/obj/test_avln_perc_pool_s90.o $N/b91/obj/test_nleach_split_s91.o"
step link_unit bash -c "$CC -o $N/b102/utW102 obj/test_rst_s102.o $N/b101/obj/test_b2w_s101.o $N/b100/obj/test_frz100_s100.o $N/b98/obj/test_d2mgate_s98.o $N/b98/obj/test_frz98_s98.o $N/b97/obj/test_sinkbud2_s97.o $N/b96/obj/test_sbdiag_s96.o $N/b94/obj/test_sink_budget_s94.o $TO $MO $NEW $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b85/tests/unit && $N/b102/utW102 -ts=rst_s102,frz100_s100,d2mgate_s98,gate3_s98,frz98_s98,deepc,sinkbud2_s97,sbdiag_s96,sink_budget_s94,nleach_split_s91,avln_perc_pool_s90,rescale_mode_s85,winter_nmin_s83,leach_v5q,leachcurn_v5q,integrator,restart_carry,bnf_v5q,fixes_v5n,layern_v5q,root_n > $N/b102/ut102.log 2>&1; tail -4 $N/b102/ut102.log"
