#!/bin/bash
# §98 (S98): build tree b98 = b97 Soil_Bgc/ModelData/Cohort patched by patchW98.py + b96 Integrator.o (unchanged); books N2_T_R98_C_<step>.time. -j1.
# Link bins/binR98 = b85 objects - {Integrator, Cohort, ModelData, Soil_Bgc, RestartData, TEM} + b98 3 objects + b96 Integrator.o + b87 RestartData.o.
# Tests: test_d2mgate_s98.cpp = b85 test_d2mgate_v5q.cpp with the suite renamed and the "3 is FATAL" check replaced by "3 accepted, 4 FATAL"
#   (+ gate-3 legacy-path cases); the b85 test_d2mgate_v5q.o is left out of the unit link (superseded). test_frz98_s98.cpp = b85 test_deepc.cpp
#   fixture (DcSoil) + gate-3 deep-C cases + FRZRH helper / ModelData cases.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init
[ -e $N/b98 ] && { echo "b98 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"
mkdir -p $T/tmp98
step() { n=$1; shift; test -e $T/out/N2_T_R98_C_$n.time && { echo "time file $n exists"; exit 1; }
  test -e $T/tmp98/r98_$n.t && { echo "tmp exists $n"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o $T/tmp98/r98_$n.t "$@"; rc=$?; python3 - <<P
t=open("$T/tmp98/r98_$n.t").read().split()[-3:]; open("$T/out/N2_T_R98_C_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R98_C_$n.time)"; return $rc; }
t0=$(date +%s.%N); mkdir -p $N/b98/include $N/b98/obj $N/b98/src/_aside $N/b98/tests/unit
for f in $N/b97/include/*; do ln -s $(readlink -f $f) $N/b98/include/$(basename $f); done
cp $S/FrozenGate98.h $N/b98/include/
for u in Soil_Bgc ModelData Cohort; do cp $N/b97/src/$u.cpp $N/b98/src/; done
python3 $S/patchW98.py $N/b98/src || exit 1
for u in Soil_Bgc ModelData Cohort; do mv $N/b98/src/$u.cpp $N/b98/src/_aside/$u.cpp.orig; mv $N/b98/src/$u.cpp.new $N/b98/src/$u.cpp; done
U=$N/b85/tests/unit; D=$N/b98/tests/unit
python3 - <<P || exit 1
s = open("$U/test_d2mgate_v5q.cpp").read()
for a, b in [('TEST_SUITE("d2mgate_v5q")', 'TEST_SUITE("d2mgate_s98")'),
             ('TEST_CASE("d2m_transfer_gate validation: integers 0/1/2 only, anything else FATAL")', 'TEST_CASE("d2m_transfer_gate validation: integers 0/1/2/3 only, anything else FATAL (S98)")'),
             ('  CHECK(ut::exit_status_of([] { ModelData m(msg(3)); }) == EXIT_FAILURE);\n', '  CHECK(ModelData(msg(3)).d2m_transfer_gate == 3);   // S98: gate 3 accepted\n  CHECK(ut::exit_status_of([] { ModelData m(msg(4)); }) == EXIT_FAILURE);\n')]:
    assert s.count(a) == 1, a; s = s.replace(a, b)
open("$D/test_d2mgate_s98.cpp", "w").write("// S98 copy of b85 tests/unit/test_d2mgate_v5q.cpp (gate 3 now valid) + gate-3 cases\n" + s + open("$S/test_gate3_part.cpp").read())
L = open("$U/test_deepc.cpp").read().splitlines(True); i0 = L.index("namespace {\n"); i1 = next(i for i in range(i0, len(L)) if L[i] == "}\n")
hdr = '// S98: gate 3 on the deep-C path (fixture copied from b85 test_deepc.cpp) + FRZRH helpers (include/FrozenGate98.h)\n#include "doctest.h"\n#include "test_helpers.h"\n#include "../../include/FrozenGate98.h"\n#include <json/json.h>\n#include <cmath>\n\n'
open("$D/test_frz98_s98.cpp", "w").write(hdr + "".join(L[i0:i1 + 1]) + open("$S/test_frz98_part.cpp").read())
P
bash $S/bk98.sh C prep $t0
cd $N/b98 || exit 1
for u in Soil_Bgc ModelData Cohort; do
  step cc_$u bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/$u.cpp -o obj/$u.o" || { echo FAILED_CC_$u; exit 1; }
done
for x in d2mgate_s98 frz98_s98; do
  step cc_test_$x bash -c "$CC -c -g -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Wno-deprecated-declarations $INC -I$N/b98/include -I$N/b85/tests/unit tests/unit/test_$x.cpp -o obj/test_$x.o" || { echo FAILED_CCT_$x; exit 1; }
done
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o obj/Cohort.o obj/Soil_Bgc.o obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
step link_bin bash -c "$CC -o $N/b98/dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS" || { echo FAILED_LINK; exit 1; }
cp -n $N/b98/dvmdostem $T/bins/binR98 && md5sum $T/bins/binR98
TO="$(ls $N/b85/tests/unit/obj/*.o | grep -v '/test_d2mgate_v5q.o$' | tr "\n" " ") $N/b85/tests/unit/obj83/test_winter_nmin.o $N/b85/tests/unit/obj85/test_n_rescale_mode.o $N/b87/obj/test_bnf_restart_warn.o $N/b90/obj/test_avln_perc_pool_s90.o $N/b91/obj/test_nleach_split_s91.o"
step link_unit bash -c "$CC -o $N/b98/utW98 obj/test_d2mgate_s98.o obj/test_frz98_s98.o $N/b97/obj/test_sinkbud2_s97.o $N/b96/obj/test_sbdiag_s96.o $N/b94/obj/test_sink_budget_s94.o $TO $MO $NEW $LIBS" || { echo FAILED_LINKU; exit 1; }
step run_unit bash -c "cd $N/b85/tests/unit && $N/b98/utW98 -ts=d2mgate_s98,gate3_s98,frz98_s98,deepc,sinkbud2_s97,sbdiag_s96,sink_budget_s94,nleach_split_s91,avln_perc_pool_s90,rescale_mode_s85,winter_nmin_s83,leach_v5q,leachcurn_v5q,integrator,restart_carry,bnf_v5q,fixes_v5n,layern_v5q,root_n > $N/b98/ut98.log 2>&1; tail -4 $N/b98/ut98.log"
