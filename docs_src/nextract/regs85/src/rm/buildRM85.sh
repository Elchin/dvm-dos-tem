#!/bin/bash
# §85 RESC build: fresh dir b85 = copy of b83 (sources + objects of the §83 build, never modified), patchRM85.py applied to b85 and to the wt (new include/RescaleMode.h, Soil_Bgc.h/.cpp, ModelData.cpp), unit test installed (own new file),
# recompile ModelData.o and Soil_Bgc.o only (no layout change: the switch is an inline variable), relink -> bins/binR85, build + run the unit tests. Booked N2_T_R85_I_<step>.time (CPU user+sys, refuses to overwrite).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init/rm85
[ -e $N/b85 ] && { echo "b85 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R85_I_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r85_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r85_$n.t").read().split()[-3:]; open("$T/out/N2_T_R85_I_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R85_I_$n.time)"; return $rc; }
step cp cp -r $N/b83 $N/b85 || exit 1
cd $N/b85 || exit 1
python3 $S/patchRM85.py . && python3 $S/patchRM85.py ../wt || { echo PATCHFAIL; exit 1; }
cp -n $S/test_n_rescale_mode.cpp tests/unit/test_n_rescale_mode.cpp; cp -n $S/test_n_rescale_mode.cpp ../wt/tests/unit/test_n_rescale_mode.cpp
for f in src/Soil_Bgc.cpp src/ModelData.cpp include/Soil_Bgc.h include/RescaleMode.h; do cmp -s $f ../wt/$f && echo same_as_wt $f || echo DIFF $f; done
step cc_ModelData bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/ModelData.cpp -o obj/ModelData.o" || { echo FAILED_CC; exit 1; }
step cc_Soil_Bgc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Soil_Bgc.cpp -o obj/Soil_Bgc.o" || { echo FAILED_CC; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
md5sum dvmdostem; cp -n dvmdostem $T/bins/binR85 && md5sum $T/bins/binR85
cd tests/unit || exit 1; mkdir -p obj85
INCU="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"; TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc bash -c "$CC -c $TF $INCU test_n_rescale_mode.cpp -o obj85/test_n_rescale_mode.o" || { echo FAILED_UTCC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM\.o$" | tr "\n" " ")
step utld bash -c "$CC -o ut85 obj83/*.o obj85/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_UTLD; exit 1; }
step utrun ./ut85 > $T/ut_B85.log 2>&1; tail -6 $T/ut_B85.log; grep -n "ERROR\|FAILED" -B2 -A6 $T/ut_B85.log | head -80
echo BUILDDONE
