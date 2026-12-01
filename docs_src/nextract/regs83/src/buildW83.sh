#!/bin/bash
# §83 WINN: fresh build dir b83 = copy of b81 (union build), winter_nmin v1 patch (patchWIN83.py, applied to b83 and the wt), recompile ModelData/Cohort/Soil_Bgc only, relink as bins/binR83; compile + link + run the new unit test and the three related existing tests (objects of tests/unit/obj80 reused, headers unchanged). CPU (user+sys) booked in out/N2_T_R83_W_<step>.time.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; cd $N || exit 1
test -e b83 && { echo "b83 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R83_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r83_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r83_$n.t").read().split()[-3:]; open("$T/out/N2_T_R83_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R83_W_$n.time)"; return $rc; }
S=$T/src/init/winn
step cp bash -c "cp -r b81 b83" || exit 1
cd b83 || exit 1
python3 $S/patchWIN83.py . $S/WinterNmin.h && python3 $S/patchWIN83.py ../wt $S/WinterNmin.h || { echo PATCHFAIL; exit 1; }
cp $S/test_winter_nmin.cpp tests/unit/test_winter_nmin.cpp; cp -n $S/test_winter_nmin.cpp ../wt/tests/unit/test_winter_nmin.cpp
for f in ModelData Cohort Soil_Bgc; do
  step cc_$f bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$f.cpp -o obj/$f.o" || { echo FAILED_CC $f; exit 1; }
done
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
for f in src/ModelData.cpp src/Cohort.cpp src/Soil_Bgc.cpp include/WinterNmin.h; do cmp ../wt/$f $f && echo "same_as_wt $f"; done; md5sum dvmdostem; cp -n dvmdostem $T/bins/binR83 && md5sum $T/bins/binR83
# unit tests
cd tests/unit || exit 1
mkdir -p obj83 && for o in test_main test_bageq test_integrator_bgc test_nimmob_thawshare_v5q; do cp -n obj80/$o.o obj83/; done
INCU="-I$CONDA_PREFIX/include -I../../include -I../../external/Fireweed/C++ -I../../external/Burnup/C++"
TF="-g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations"
step utcc bash -c "$CC -c $TF $INCU test_winter_nmin.cpp -o obj83/test_winter_nmin.o" || { echo FAILED_UTCC; exit 1; }
MO=$(ls ../../obj/*.o | grep -v "/TEM\.o$" | tr "\n" " ")
step utld bash -c "$CC -o ut83 obj83/*.o $MO -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke" || { echo FAILED_UTLD; exit 1; }
step utrun ./ut83 > $T/ut_B83.log 2>&1; tail -6 $T/ut_B83.log
echo BUILDDONE
