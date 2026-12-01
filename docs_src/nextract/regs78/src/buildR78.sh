#!/bin/bash
# §78 R0: fresh build dir from the committed HEAD of the feat/hg-nextract worktree (git archive, no repo change), union binary + unit-test binary; CPU (user+sys) of every step to out/N2_T_R78_c_*.time (seconds in the WALL field)
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b78; cd ~/tem-dev/nextract || exit 1
test -e $B && { echo "exists $B"; exit 1; }
mkdir -p $B && git -C wt archive HEAD | tar -x -C $B || exit 1
echo "HEAD $(git -C wt rev-parse --short=8 HEAD) extracted to $B $(date -u +%T)"
cd $B; test -e $T/out/N2_T_R78_c_build.time && { echo time-file-exists; exit 1; }
/usr/bin/time -f "WALL=%U+%S real=%e" -o /tmp/r78_build.t env J=2 bash ~/tem-dev/build.sh $B > $T/build_R78.log 2>&1; rc=$?
echo "model rc=$rc $(date -u +%T) $(cat /tmp/r78_build.t)"
python3 - <<P
import re; t=open("/tmp/r78_build.t").read(); m=re.search(r"WALL=([\d.]+)\+([\d.]+) real=([\d.]+)",t); open("$T/out/N2_T_R78_c_build.time","w").write("WALL=%.2f real=%s user+sys CPU s\n"%(float(m.group(1))+float(m.group(2)),m.group(3)))
P
[ $rc -eq 0 ] && cp -n dvmdostem $T/bins/binR78 && md5sum $T/bins/binR78
echo BUILDDONE
