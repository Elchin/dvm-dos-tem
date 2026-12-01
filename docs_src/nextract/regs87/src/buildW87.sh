#!/bin/bash
# §87 item 2: build tree b87 (real include dir = symlinks to b85/include + the new header; objects of b85 untouched). Compile RestartData.cpp + the new unit test, link bins/binR87 and a unit-test binary, run the new unit tests. Books N2_T_R87_W_<step>.time.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract
[ -e $N/b87/obj ] && { echo "b87 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R87_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r87_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r87_$n.t").read().split()[-3:]; open("$T/out/N2_T_R87_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R87_W_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b87/include $N/b87/obj; for f in $N/b85/include/*; do ln -s $f $N/b87/include/$(basename $f); done
cp $T/src/init/BnfRestartWarn.h $N/b87/include/BnfRestartWarn.h; python3 $T/src/init/patchW87.py || exit 1
bash $T/src/init/bk87.sh W prep $t0
cd $N/b87 || exit 1
step cc_RestartData bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/RestartData.cpp -o obj/RestartData.o" || { echo FAILED_CC; exit 1; }
step cc_test bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b87/include -I$N/b85/include -I$N/b85/tests/unit tests/unit/test_bnf_restart_warn.cpp -o obj/test_bnf_restart_warn.o" || { echo FAILED_CCT; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v "/RestartData.o$" | grep -v "/TEM.o$" | tr "\n" " ")
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b87/dvmdostem $N/b85/obj/TEM.o $MO obj/RestartData.o $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b87/dvmdostem $T/bins/binR87 && md5sum $T/bins/binR87
TO=$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ")
step link_unit bash -c "$CC -o $N/b87/utW87 obj/test_bnf_restart_warn.o $TO $MO obj/RestartData.o $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b87 && ./utW87 -ts=bnf_restart_warn,restart_carry 2>&1 | tail -8"
