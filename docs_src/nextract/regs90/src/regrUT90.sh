#!/bin/bash
# §90: regression unit binary utR90 = all b85 unit objects + the s83 / s85 test objects (obj83/obj85) + the new s90 test, linked against the
# patched Soil_Bgc.o / ModelData.o; runs the N-cycle suites (pre-existing tests must still pass with the switches present but off).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; G=r1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; CC=$CXX
step() { n=$1_$G; shift; test -e $T/out/N2_T_R90_W_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r90_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r90_$n.t").read().split()[-3:]; open("$T/out/N2_T_R90_W_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R90_W_$n.time)"; return $rc; }
cd $N/b90 || exit 1; [ -e utR90 ] && { echo "utR90 exists"; exit 1; }
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" | tr "\n" " ")
NEW="obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
TO="$(ls $N/b85/tests/unit/obj/*.o | tr "\n" " ") $N/b85/tests/unit/obj83/test_winter_nmin.o $N/b85/tests/unit/obj85/test_n_rescale_mode.o $N/b87/obj/test_bnf_restart_warn.o"
step link_regr bash -c "$CC -o $N/b90/utR90 obj/test_avln_perc_pool_s90.o $TO $MO $NEW $LIBS" || exit 1
./utR90 -lts 2>/dev/null | grep -v "^\[doctest\]\|^====" | tr -s " \n" " " > $N/b90/utR90_suites.txt
SU=$(tr " " "\n" < $N/b90/utR90_suites.txt | grep -i -e winter -e rescale -e leach -e layern -e root_n -e co2_nlost -e fixes_v5n -e fixes_v5k -e don -e eq_nunlim -e nuptake -e negpool -e bnf -e restart -e avln_perc -e cnn | tr "\n" "," | sed "s/,$//")
echo "suites: $SU"
step run_regr bash -c "cd $N/b90 && ./utR90 -ts=$SU > $N/b90/utR90.log 2>&1; tail -5 $N/b90/utR90.log"
