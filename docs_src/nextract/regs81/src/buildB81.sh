#!/bin/bash
# §81 SPINCONV: fresh build dir b81 = copy of b80 (sources + objects of the §80 build), TEM.cpp patched (patchTEM81.py; the same patch is applied to the wt), only TEM.o recompiled, relinked as bins/binR81. CPU (user+sys) booked in out/N2_T_R81_S_c_*.time.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; cd $N || exit 1
test -e b81 && { echo "b81 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R81_S_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r81_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r81_$n.t").read().split()[-3:]; open("$T/out/N2_T_R81_S_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R81_S_c_$n.time)"; return $rc; }
step cp bash -c "cp -r b80 b81" || exit 1
cd b81 || exit 1
python3 $T/src/init/patchTEM81.py src/TEM.cpp && python3 $T/src/init/patchTEM81.py ../wt/src/TEM.cpp || { echo PATCHFAIL; exit 1; }
step cc bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/TEM.cpp -o obj/TEM.o" || { echo FAILED_CC; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
cmp ../wt/src/TEM.cpp src/TEM.cpp && echo same_as_wt; md5sum dvmdostem; cp -n dvmdostem $T/bins/binR81 && md5sum $T/bins/binR81; echo BUILDDONE
