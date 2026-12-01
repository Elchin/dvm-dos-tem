#!/bin/bash
# §80 BAGEQ unit tests: compile test_main + test_bageq + two neighbouring suites (nimmob_thawshare_v5q, integrator) against the b80 model objects, link, run. NOT the full suite (the full run
# was 551 s in §78 = 0.153 core-h, more than the whole cap). CPU of each step -> out/N2_T_R80_c_ut*.time.
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b80; cd $B/tests/unit || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"
cp -n $T/src/init/test_bageq.cpp test_bageq.cpp; cp -n $T/src/init/test_bageq.cpp /dev/null
mkdir -p obj80
step() { n=$1; shift; test -e $T/out/N2_T_R80_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r80_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r80_$n.t").read().split()[-3:]; open("$T/out/N2_T_R80_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R80_c_$n.time)"; return $rc; }
TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc bash -c "for f in test_main test_bageq test_nimmob_thawshare_v5q test_integrator_bgc; do $CC -c $TF $INC \$f.cpp -o obj80/\$f.o || exit 1; done" || { echo FAILED_CC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM.o")
step utld bash -c "$CC -o ut80 obj80/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_LD; exit 1; }
step utrun ./ut80 > $T/ut_B80.log 2>&1; tail -5 $T/ut_B80.log
echo UTDONE
