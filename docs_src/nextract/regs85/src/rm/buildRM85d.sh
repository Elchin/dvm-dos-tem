#!/bin/bash
# §85 RESC build, part 4 (v1-v3 of the unit test did not compile: const-qualified helper): install test v2 over the b85 / wt copy of the (new, uncommitted) test file, compile, link, run. Booked utcc4, utld, utrun.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init/rm85
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX
step() { n=$1; shift; test -e $T/out/N2_T_R85_I_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r85_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r85_$n.t").read().split()[-3:]; open("$T/out/N2_T_R85_I_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R85_I_$n.time)"; return $rc; }
cd $N/b85/tests/unit || exit 1
cp $S/test_n_rescale_mode_v4.cpp test_n_rescale_mode.cpp; cp $S/test_n_rescale_mode_v2.cpp ../../../wt/tests/unit/test_n_rescale_mode.cpp
INCU="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"; TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc4 bash -c "$CC -c $TF $INCU test_n_rescale_mode.cpp -o obj85/test_n_rescale_mode.o" || { echo FAILED_UTCC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM\.o$" | tr "\n" " ")
step utld4 bash -c "$CC -o ut85 obj83/*.o obj85/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_UTLD; exit 1; }
step utrun4 ./ut85 > $T/ut_B85.log 2>&1; tail -6 $T/ut_B85.log; grep -n "ERROR\|FAILED" -B2 -A6 $T/ut_B85.log | head -90
echo BUILDDONE
