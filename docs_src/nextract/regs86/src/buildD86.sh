#!/bin/bash
# §86 item 1: debug build of ONE file. b86 = new dir (symlinks to b85 include/external; objects of b85 untouched); patched Snow_Env.cpp (default-off dump) compiled to b86/obj, relinked -> bins/binR86d. Booked N2_T_R86_D_<step>.time (refuses to overwrite).
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract
[ -e $N/b86/obj ] && { echo "b86 exists"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R86_D_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r86_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r86_$n.t").read().split()[-3:]; open("$T/out/N2_T_R86_D_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(cat $T/out/N2_T_R86_D_$n.time)"; return $rc; }
python3 $T/src/init/patchD86.py || exit 1
cd $N/b86 || exit 1; mkdir -p obj; ln -s ../b85/include include; ln -s ../b85/external external
step cc_Snow_Env bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/Snow_Env.cpp -o obj/Snow_Env.o" || { echo FAILED_CC; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1 | sed 's# obj/# ../b85/obj/#g; s#../b85/obj/Snow_Env.o#obj/Snow_Env.o#')
cd $N/b85 || exit 1
step link bash -c "$(echo "$LINK" | sed 's#-o dvmdostem#-o ../b86/dvmdostem#; s# obj/Snow_Env.o# ../b86/obj/Snow_Env.o#')" || { echo FAILED_LINK; exit 1; }
cd $N/b86; ls -la dvmdostem && cp -n dvmdostem $T/bins/binR86d && md5sum $T/bins/binR86d
