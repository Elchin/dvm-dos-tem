#!/bin/bash
# §80: fix: the default constructor ModelData() reset bageq::on (a process-wide flag) to 0 after the config was parsed (another object is default-constructed later), so bageq_diag 1 never took effect. Remove that reset line (the flag starts at 0 as an inline variable and is set by the parsed key only), recompile ModelData.cpp, relink, new binary bins/binR80b. CPU in out/N2_T_R80_c_cc_d.time / c_link3.time.
set -u; T=~/tem-dev/hg_t2; B=~/tem-dev/nextract/b80; cd $B || exit 1
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I external/Fireweed/C++ -I external/Burnup/C++"
step() { n=$1; shift; test -e $T/out/N2_T_R80_c_$n.time && { echo "time file $n exists"; exit 1; }
  /usr/bin/time -f "%U %S %e" -o /tmp/r80_$n.t "$@"; rc=$?; python3 - <<P
t=open("/tmp/r80_$n.t").read().split()[-3:]; open("$T/out/N2_T_R80_c_$n.time","w").write("WALL=%.2f real=%s user+sys CPU s rc=$rc\n"%(float(t[0])+float(t[1]),t[2]))
P
  echo "$n rc=$rc $(date -u +%T) $(cat $T/out/N2_T_R80_c_$n.time)"; return $rc; }
for f in ../wt/src/ModelData.cpp src/ModelData.cpp; do python3 - $f <<'PY'
import sys; p=sys.argv[1]; s=open(p).read(); a="  bageq::on = 0; // BAGEQ (section 80) (off)\n"; assert s.count(a)==1; open(p,"w").write(s.replace(a,"  // BAGEQ (section 80): bageq::on is deliberately NOT reset here (process-wide flag, parsed from model_settings.bageq_diag by ModelData(Json))\n"))
PY
done
step cc_d bash -c "$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\\\"\\\" $INC src/ModelData.cpp -o obj/ModelData.o" || { echo FAILED; exit 1; }
LINK=$(grep -- "-o dvmdostem" /tmp/mk80.txt | head -1)
step link3 bash -c "$LINK" || { echo FAILED_LINK; exit 1; }
cmp ../wt/src/ModelData.cpp src/ModelData.cpp && echo same_as_wt; md5sum dvmdostem; cp -n dvmdostem $T/bins/binR80b && md5sum $T/bins/binR80b; echo BUILDDONE
