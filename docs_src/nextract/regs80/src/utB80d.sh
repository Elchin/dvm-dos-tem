#!/bin/bash
# §80: rebuild only test_bageq (corrected version: net_raw checked against getNetmin directly), relink, run. The v1 test failed 1 case (5 assertions, a wrong test expectation, not model code).
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b80; cd $B/tests/unit || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R80_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r80_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r80_$n.t").read().split()[-3:]; open("$T/out/N2_T_R80_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R80_c_$n.time)"; return $rc; }
TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc2 bash -c "$CC -c $TF $INC test_bageq.cpp -o obj80/test_bageq.o" || { echo FAILED_CC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM\.o$" | tr "\n" " ")
step utld4 bash -c "$CC -o ut80 obj80/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_LD; exit 1; }
step utrun4 ./ut80 > $T/ut_B80_v2.log 2>&1; tail -5 $T/ut_B80_v2.log
echo UTDONE
