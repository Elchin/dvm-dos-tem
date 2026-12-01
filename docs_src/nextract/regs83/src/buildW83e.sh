#!/bin/bash
# §83 WINN fix 1 build: patch Soil_Bgc.cpp in b83 and the wt (patchWIN83b.py), install test v4 (own new file), recompile Soil_Bgc.o, relink -> bins/binR83b (binR83 = first version, kept), rebuild + run the unit tests. Booked W_cc2_Soil_Bgc, W_link2, W_utcc4, W_utld4, W_utrun4.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init/winn; cd $N/b83 || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R83_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r83_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r83_$n.t").read().split()[-3:]; open("$T/out/N2_T_R83_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R83_W_$n.time)"; return $rc; }
python3 $S/patchWIN83b.py . && python3 $S/patchWIN83b.py ../wt || { echo PATCHFAIL; exit 1; }
cmp -s $S/test_winter_nmin_v3.cpp tests/unit/test_winter_nmin.cpp || { echo "unexpected test file"; exit 1; }
cp $S/test_winter_nmin_v4.cpp tests/unit/test_winter_nmin.cpp; cp $S/test_winter_nmin_v4.cpp ../wt/tests/unit/test_winter_nmin.cpp
step cc2_Soil_Bgc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Soil_Bgc.cpp -o obj/Soil_Bgc.o" || { echo FAILED_CC; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link2 bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
cmp ../wt/src/Soil_Bgc.cpp src/Soil_Bgc.cpp && echo same_as_wt; md5sum dvmdostem; cp -n dvmdostem $T/bins/binR83b && md5sum $T/bins/binR83b
cd tests/unit || exit 1
INCU="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"; TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc4 bash -c "$CC -c $TF $INCU test_winter_nmin.cpp -o obj83/test_winter_nmin.o" || { echo FAILED_UTCC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM\.o$" | tr "\n" " ")
step utld4 bash -c "$CC -o ut83b obj83/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_UTLD; exit 1; }
step utrun4 ./ut83b > $T/ut_B83b.log 2>&1; tail -6 $T/ut_B83b.log; grep -n "ERROR" -A3 $T/ut_B83b.log | head -30
echo BUILDDONE
