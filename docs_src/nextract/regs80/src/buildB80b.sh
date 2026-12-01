#!/bin/bash
# §80: comment-only fix in src/Cohort.cpp (layer type codes: 0 moss, 1 fibric, 2 humic, 3 mineral), recompile that one file, relink. CPU in out/N2_T_R80_c_cc_c.time / c_link2.time.
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b80; cd $B || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R80_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r80_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r80_$n.t").read().split()[-3:]; open("$T/out/N2_T_R80_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R80_c_$n.time)"; return $rc; }
sed -i 's|columns: yr (stage year), m (0 = Jan), il, type (1 moss, 2 fibric, 3 humic,|columns: stage, yr (stage year, 0-based), m (0 = Jan), il, type (0 moss, 1 fibric, 2 humic, 3 mineral,|; s|^// 0 mineral), z, dz, then the monthly integrals|// as CohortData m_soil.type), z, dz, then the monthly integrals|' ../wt/src/Cohort.cpp src/Cohort.cpp
grep -n "type (0 moss" -A1 src/Cohort.cpp | cut -c1-160
step cc_c bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Cohort.cpp -o obj/Cohort.o" || { echo FAILED; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link2 bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
md5sum dvmdostem; cmp ../wt/src/Cohort.cpp src/Cohort.cpp && echo same_as_wt; cp -n dvmdostem $T/bins/binR80 && md5sum $T/bins/binR80; echo BUILDDONE
