#!/bin/bash
# §78 R0 (third attempt (b = external exists with only ExternalReadMe.txt; cp -rn merges)): b78 exists (git archive of HEAD 68cd3e21, missing the submodule dirs external/Fireweed and external/Burnup, which the first build needed); copy them with cp -n from the wt worktree (read only), then build with -j2 and the unit tests. CPU (user+sys) of each step in out/N2_T_R78_c_*.time (seconds in the WALL field). The failed first attempt (8.1 s) stays counted in N2_T_R78_c_build.time.
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b78; cd $B || exit 1
ls external | head -3
mkdir -p external && cp -rn ~/tem-dev/nextract/wt/external/. external/ || exit 1
step() { n=$1; shift; test -e $T/out/N2_T_R78_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r78_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r78_$n.t").read().split()[-3:]; open("$T/out/N2_T_R78_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R78_c_$n.time)"; return $rc; }
step build2 env J=2 bash ~/tem-dev/build.sh $B > $T/build_R78b.log 2>&1 || { echo FAILED; tail -5 $T/build_R78b.log; exit 1; }
cp -n dvmdostem $T/bins/binR78 && md5sum $T/bins/binR78
echo MODELDONE
step unit env J=2 bash ~/tem-dev/build.sh $B unittest > $T/ut_R78.log 2>&1; tail -4 $T/ut_R78.log
echo BUILDDONE
