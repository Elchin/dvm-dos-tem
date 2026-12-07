#!/bin/bash
# S108 tests (after header style fix): standalone d2mcn test + relinked suite with the fixed d2mgate test object (compiled in buildW108b).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=$N/wt/docs_src/nextract/regs108
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=c_$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r108c_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r108c_$n.t").read().split()[-3:]; open("$T/out/N2_T_R108_C_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-10 $T/out/N2_T_R108_C_$n.time)"; return $rc; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b107/obj/Cohort.o $N/b108/obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
cd $N/b108
step cc_t108 bash -c "$CC -std=c++20 -Wall -Werror -I$N/b108/include $INC tests/unit/test_d2mcn_s108.cpp -o $N/b108/utR108 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib" || exit 1
step run_t108 bash -c "$N/b108/utR108 > $N/b108/ut108.log 2>&1; rc=\$?; cat $N/b108/ut108.log; exit \$rc"
cd $N/b108/tests/unit
TO=$(ls $N/b85/tests/unit/obj/*.o | grep -v "/test_d2mgate_v5q.o$" | tr "\n" " ")
step link_suite bash -c "$CC -o dvmdostem_unittest $TO obj/test_d2mgate_v5q.o $MO $NEW $LIBS" || exit 1
step run_suite bash -c "timeout 40 ./dvmdostem_unittest > suite108.log 2>&1; grep -a \"test cases:\|assertions:\" suite108.log; grep -a \"^TEST CASE\" suite108.log | grep -v xfail | head -3; exit 0"
