#!/bin/bash
# §80 BAGEQ: incremental build of the union binary in the fresh dir b80 (copy of b78 = git archive 68cd3e21 with its objects) after the BAGEQ patch
# (src/Cohort.cpp Integrator.cpp ModelData.cpp Soil_Bgc.cpp, include/BagEq.h): recompile only these four files (2 parallel), relink. CPU (user+sys) of
# each step in out/N2_T_R80_c_*.time (seconds in the WALL field).
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b80; cd $B || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R80_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r80_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r80_$n.t").read().split()[-3:]; open("$T/out/N2_T_R80_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R80_c_$n.time)"; return $rc; }
cc() { $CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\"\" $INC src/$1.cpp -o obj/$1.o; }
export -f cc 2>/dev/null; export CC INC
step cc_a bash -c "$(declare -f cc); cc Soil_Bgc; cc Integrator; cc ModelData" || { echo FAILED_A; exit 1; }
step cc_b bash -c "$(declare -f cc); cc Cohort" || { echo FAILED_B; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
md5sum dvmdostem; echo BUILDDONE
