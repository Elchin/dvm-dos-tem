#!/bin/bash
# S116 test fixes on the branch: (1) b2w_unit_s101.nc.b2warm.json and rst_unit_bad_s102.thermal.txt are artifacts the s101/s102 tests WRITE (not fixtures);
# copying the s101 one made the guard case fail (sidecar present) -> moved to regs116/_aside, and in the b116 run dir; suite rerun.
# (2) standalone test_d2mcn_s109 expected the pre-§110 guard default 1.10; Restart109.h v109c default is 1.20 (§110, t333u) -> expectation updated.
# (3) test_rst_s103: header Restart103.h trips -Wmisleading-indentation under -Wall -Werror with this compiler -> compiled with -Wno-misleading-indentation (header unchanged).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; WT=$N/wt; S=$T/src/init; W=$WT/docs_src/nextract/regs116
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build; CC=$CXX; INC="-I$CONDA_PREFIX/include"
step() { n=$1; shift; /usr/bin/time -f "%U %S %e" -o $W/_aside/time/r116_$n.t "$@"; rc=$?; python3 - <<P
t=open("$W/_aside/time/r116_$n.t").read().split()[-3:]; open("$T/out/N2_T_R116_B_$n.time","w").write("WALL=%.2f rc=$rc\n"%(float(t[0])+float(t[1])))
P
  echo "$n rc=$rc $(cut -c1-12 $T/out/N2_T_R116_B_$n.time)"; return $rc; }
mkdir -p $W/_aside/test_artifacts $N/b116/tests/unit/_aside $N/b116/tests/standalone/_aside
mv $WT/tests/unit/b2w_unit_s101.nc.b2warm.json $WT/tests/unit/rst_unit_bad_s102.thermal.txt $W/_aside/test_artifacts/
mv $N/b116/tests/unit/b2w_unit_s101.nc.b2warm.json $N/b116/tests/unit/rst_unit_bad_s102.thermal.txt $N/b116/tests/unit/suite116.log $N/b116/tests/unit/_aside/
python3 - <<P
from pathlib import Path
p = Path("$WT/tests/standalone_nx/test_d2mcn_s109.cpp"); t = p.read_text()
old = 'CHECK(d2mcn::parse109(J("{}")) == "" && d2mcn::mode == 0 && d2mcn::guard == 1.10);'
assert t.count(old) == 1; p.write_text(t.replace(old, 'CHECK(d2mcn::parse109(J("{}")) == "" && d2mcn::mode == 0 && d2mcn::guard == 1.20);   // default 1.20 since S110 (was 1.10 in S109)'))
P
cd $N/b116/tests/unit
step run_suite2 bash -c "timeout 120 ./dvmdostem_unittest > suite116.log 2>&1; echo rc=\$?; grep -a \"test cases:\|assertions:\" suite116.log; exit 0"
grep -a "ERROR" suite116.log | sort | uniq -c; grep -a "^TEST CASE" suite116.log | sort | uniq -c
ls $N/b116/tests/unit/*.json 2>/dev/null && mv $N/b116/tests/unit/b2w_unit_s101.nc.b2warm.json $N/b116/tests/unit/_aside/b2w_unit_s101.nc.b2warm.json.run2
cp suite116.log $W/data/suite116.log
cd $N/b116/tests/standalone; mv test_d2mcn_s109.cpp test_d2mcn_s109 test_d2mcn_s109.log test_rst_s103.cpp _aside/ 2>/dev/null; cp $WT/tests/standalone_nx/test_d2mcn_s109.cpp $WT/tests/standalone_nx/test_rst_s103.cpp .
step cc_sa2_test_rst_s103 bash -c "$CC -std=c++20 -Wall -Werror -Wno-misleading-indentation -I$WT/include $INC test_rst_s103.cpp -o test_rst_s103 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
step run_sa2_test_rst_s103 bash -c "./test_rst_s103 . > test_rst_s103.log 2>&1; rc=\$?; tail -1 test_rst_s103.log; exit \$rc"
step cc_sa2_test_d2mcn_s109 bash -c "$CC -std=c++20 -Wall -Werror -I$WT/include $INC test_d2mcn_s109.cpp -o test_d2mcn_s109 -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
step run_sa2_test_d2mcn_s109 bash -c "./test_d2mcn_s109 > test_d2mcn_s109.log 2>&1; rc=\$?; tail -1 test_d2mcn_s109.log; exit \$rc"
cat test_*.log > $W/data/standalone116.log; grep -h "pass\|checks" test_*.log
cp $S/fix116.sh $W/src/
echo FIX116_DONE
