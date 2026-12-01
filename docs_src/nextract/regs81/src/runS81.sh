#!/bin/bash
# §81 item 4 SPINCONV: eq stage CONTINUED for 500 yr from a copy of the end-of-eq restart of the A arms (mode 1 off), binR81 (TEM_EQ_FROM_RESTART=1, default-off driver switch), yearly output only.
# F1 first (measures the eq rate), INITA only if it fits the HARD cap 0.12 core-h (incl. compile, tests and analysis; reserve 0.002 for the analysis), B6 dropped first. Per-run timeouts from the remaining budget.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR81; LG="python3 src/init/ledgerR81.py SPC"
mk() { python3 src/init/prepT81.py $1 --src $2 --restart eq --prefix S --spec same --nc eq > /dev/null || exit 3
  python3 - $T/sites2/N2_T_R81_S_$1/spec.csv <<'PY'
import sys; p = sys.argv[1]; keep = {"MINEC", "SHLWC", "DEEPC", "ORGN", "AVLN", "LAYERDZ", "LAYERTYPE", "NINPUT", "NLOST", "VEGNTOT", "DEADN", "DWDN", "VEGC", "NPP"}
L = open(p).read().splitlines(); open(p, "w").write("\n".join([L[0]] + [l for l in L[1:] if l.split(",")[0] in keep]) + "\n")
PY
}
run() { local nm=$1 to=$2 d=$T/sites2/N2_T_R81_S_$1 tf=$T/out/N2_T_R81_S_run_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  local t0=$(date +%s.%N)
  ( cd $d && env TEM_EQ_FROM_RESTART=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $to $BN -f config.js -l fatal -p 0 -e 500 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf) used $($LG)"; }
mk FA N2_T_R78_FA; run FA 230
python3 -c "import sys; sys.exit(0 if 0.12 - $($LG) - 0.002 >= 200.0/3600 else 1)" && { mk IA N2_T_R79_IA; TO=$(python3 -c "print(int((0.12 - $($LG) - 0.002) * 3600))"); run IA $TO; } || echo "SKIP INITA (cap guard: used $($LG))"
echo "SKIP B6 (dropped first, cap)"; echo RUNDONE
