#!/bin/bash
# §83 WINN continuation 2: the unit test fixture lacked lay(); install test v2 (own new file) in b83 and the wt, rebuild the test, link, run. Booked as W_utcc3/utld3/utrun3.
set -u; T=~/tem-dev/hg_t2
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R83_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r83_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r83_$n.t").read().split()[-3:]; open("$T/out/N2_T_R83_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R83_W_$n.time)"; return $rc; }
S=$T/src/init/winn
cd ~/tem-dev/nextract/b83 || exit 1; cmp -s $S/test_winter_nmin_v2.cpp tests/unit/test_winter_nmin.cpp && cp $S/test_winter_nmin_v3.cpp tests/unit/test_winter_nmin.cpp && cp $S/test_winter_nmin_v3.cpp ../wt/tests/unit/test_winter_nmin.cpp && echo test_v2_installed
# unit tests
cd tests/unit || exit 1
mkdir -p obj83 && for o in test_main test_bageq test_integrator_bgc test_nimmob_thawshare_v5q; do cp -n obj80/$o.o obj83/; done
INCU="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"
TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc3 bash -c "$CC -c $TF $INCU test_winter_nmin.cpp -o obj83/test_winter_nmin.o" || { echo FAILED_UTCC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM\.o$" | tr "\n" " ")
step utld3 bash -c "$CC -o ut83 obj83/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_UTLD; exit 1; }
step utrun3 ./ut83 > $T/ut_B83.log 2>&1; tail -6 $T/ut_B83.log
echo BUILDDONE
