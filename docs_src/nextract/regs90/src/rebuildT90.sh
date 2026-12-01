#!/bin/bash
# §90: recompile + relink + rerun the unit test only (after a test-file fix). usage: rebuildT90.sh TAG ; books N2_T_R90_W_<step>_TAG.time
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init; G=$1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
step() { n=$1_$G; shift; test -e $T/out/N2_T_R90_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r90_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r90_$n.t").read().split()[-3:]; open("$T/out/N2_T_R90_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R90_W_$n.time)"; return $rc; }
cd $N/b90 || exit 1
mkdir -p _aside/$G; for f in tests/unit/test_avln_perc_pool_s90.cpp obj/test_avln_perc_pool_s90.o utW90 ut90.log; do [ -e $f ] && mv $f _aside/$G/; done
cp $S/test_avln_perc_pool_s90.cpp tests/unit/
step cc_test bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b90/include -I$N/b85/tests/unit tests/unit/test_avln_perc_pool_s90.cpp -o obj/test_avln_perc_pool_s90.o" || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" | tr "\n" " ")
NEW="obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
TO=$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ")
step link_unit bash -c "$CC -o $N/b90/utW90 obj/test_avln_perc_pool_s90.o $TO $MO $NEW $LIBS" || exit 1
step run_unit bash -c "cd $N/b90 && ./utW90 -ts=avln_perc_pool_s90,rescale_mode_s85 > $N/b90/ut90.log 2>&1; tail -5 $N/b90/ut90.log"
