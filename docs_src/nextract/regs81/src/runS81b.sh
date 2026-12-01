#!/bin/bash
# §81 item 4 SPINCONV, B6 arm (added because F1 ran at 0.215 s/yr, half the planned rate, so the cap allows it): eq +500 yr from a copy of B6 A's end-of-eq restart (N2_T_R79_BA, eq length 700). Guard: remaining cap - 0.002 must cover 150 s.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR81.py SPC"
python3 -c "import sys; sys.exit(0 if 0.12 - $($LG) - 0.002 >= 150.0/3600 else 1)" || { echo "SKIP B6 (cap guard: used $($LG))"; exit 0; }
python3 src/init/prepT81.py BA --src N2_T_R79_BA --restart eq --prefix S --spec same --nc eq > /dev/null || exit 3
python3 - $T/sites2/N2_T_R81_S_BA/spec.csv <<'PY'
import sys; p = sys.argv[1]; keep = {"MINEC", "SHLWC", "DEEPC", "ORGN", "AVLN", "LAYERDZ", "LAYERTYPE", "NINPUT", "NLOST", "VEGNTOT", "DEADN", "DWDN", "VEGC", "NPP"}
L = open(p).read().splitlines(); open(p, "w").write("\n".join([L[0]] + [l for l in L[1:] if l.split(",")[0] in keep]) + "\n")
PY
TO=$(python3 -c "print(int(min(230, (0.12 - $($LG) - 0.002) * 3600)))"); d=$T/sites2/N2_T_R81_S_BA; tf=$T/out/N2_T_R81_S_run_BA.time; [ -e $tf ] && { echo "time file exists"; exit 4; }
t0=$(date +%s.%N)
( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $TO $BN -f config.js -l fatal -p 0 -e 500 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > $tf; echo "BA $(tail -n1 $d/run.log) $(cat $tf) used $($LG)"; echo RUNDONE_B
