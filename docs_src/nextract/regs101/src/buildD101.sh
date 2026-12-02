#!/bin/bash
# §101 item 2: DEBUG tree b101d = b100 with Cohort.cpp patched by patchD101.py (HAND101 state dump, env-gated); bins/binR101d (debug only, never production).
# Books N2_T_R101_D_<step>.time. -j1.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b101d ] && { echo "b101d exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R101_D_$n.time && { echo "time file $n exists"; exit 1; }
  test -e $T/tmp101/r101_$n.t && { echo "tmp exists $n"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $T/tmp101/r101_$n.t "$@"; rc=$?; python3 - <<P
t=open("$T/tmp101/r101_$n.t").read().split()[-3:]; open("$T/out/N2_T_R101_D_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R101_D_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b101d/include $N/b101d/obj $N/b101d/src/_aside
for f in $N/b100/include/*; do ln -s $(readlink -f $f) $N/b101d/include/$(basename $f); done
cp $N/b100/src/Cohort.cpp $N/b101d/src/
python3 $S/patchD101.py $N/b101d/src || exit 1
mv $N/b101d/src/Cohort.cpp $N/b101d/src/_aside/Cohort.cpp.orig; mv $N/b101d/src/Cohort.cpp.new $N/b101d/src/Cohort.cpp
bash $S/bk101.sh D prep $t0
cd $N/b101d || exit 1
step cc_Cohort bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-invalid-offsetof -DGIT_SHA=\\\"\\\" $INC src/Cohort.cpp -o obj/Cohort.o" || { echo FAILED_CC; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o $N/b100/obj/Soil_Bgc.o $N/b100/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b101d/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b101d/dvmdostem $T/bins/binR101d && md5sum $T/bins/binR101d
