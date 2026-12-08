#!/bin/bash
# S114: relink the full doctest suite with the b110 Soil_Bgc.o (current code; no code change in S114) and run it (cap 60 s). Books user+sys of link and run.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; W=$N/wt/docs_src/nextract/regs114; mkdir -p $W/_aside/time
[ -e $N/b114 ] && { echo exists; exit 1; }; mkdir -p $N/b114/tests/unit
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; CC=$CXX
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r114_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r114_$n.t").read().split()[-3:]; open("$T/out/N2_T_R114_U_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-10 $T/out/N2_T_R114_U_$n.time)"; return $rc; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b107/obj/Cohort.o $N/b110/obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
cd $N/b114/tests/unit; TO=$(ls $N/b85/tests/unit/obj/*.o | grep -v "/test_d2mgate_v5q.o$" | tr "\n" " ")
step link_suite bash -c "$CC -o dvmdostem_unittest $TO $N/b108/tests/unit/obj/test_d2mgate_v5q.o $MO $NEW $LIBS" || exit 1
step run_suite bash -c "timeout 60 ./dvmdostem_unittest > suite114.log 2>&1; grep -a \"test cases:\|assertions:\" suite114.log; grep -a \"^TEST CASE\" suite114.log | grep -v xfail | head -3; exit 0"
cp suite114.log $W/data/suite114.log 2>/dev/null
