#!/bin/bash
# §85 item 1 identity-off: 4 fresh sites (copies of N2_T_R81_T_BA: params, config, sp restart; prepT85.py) tr 4 yr, bageq_diag 1 as the source config: A = binR83b key absent (reference), B = binR85 key absent, C = binR85 n_rescale_mode 0 explicit,
# D = binR85 n_rescale_mode 1 (smoke only: runs, differs, NOT scored). All output files compared byte for byte with cmp (config_record.js excluded: it carries the site path). Booked I_prep, I_run_<X>, I_cmp.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG="python3 src/init/ledgerR85.py RMODE"
t0=$(date +%s.%N)
python3 src/init/prepT85.py A --src N2_T_R81_T_BA --restart sp --prefix I | cut -c1-100
python3 src/init/prepT85.py B --src N2_T_R81_T_BA --restart sp --prefix I | cut -c1-100
python3 src/init/prepT85.py C --src N2_T_R81_T_BA --restart sp --prefix I --set n_rescale_mode=0 | cut -c1-100
python3 src/init/prepT85.py D --src N2_T_R81_T_BA --restart sp --prefix I --set n_rescale_mode=1 | cut -c1-100
python3 -c "import time; print('WALL=%.2f' % (time.time()-$t0))" > out/N2_T_R85_I_prep.time
run() { local nm=$1 bn=$2 d=$T/sites2/N2_T_R85_I_$1 tf=$T/out/N2_T_R85_I_run_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  python3 -c "import sys; sys.exit(0 if 0.03 - $($LG) >= 0.004 else 1)" || { echo "SKIP $nm (cap guard, used $($LG))"; return 5; }
  local t1=$(date +%s.%N)
  ( cd $d && env BAGEQ_Y0=0 BAGEQ_Y1=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 25 $bn -f config.js -l fatal -p 0 -e 0 -s 0 -t 4 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  python3 -c "import time; print('WALL=%.2f' % (time.time()-$t1))" > $tf; echo "$nm $(tail -n1 $d/run.log) $(cat $tf)"; }
run A $T/bins/binR83b; run B $T/bins/binR85; run C $T/bins/binR85; run D $T/bins/binR85
t2=$(date +%s.%N)
for X in B C D; do n=0; bad=""; for f in $(ls sites2/N2_T_R85_I_A/output); do [ $f = config_record.js ] && continue; n=$((n+1)); cmp -s sites2/N2_T_R85_I_A/output/$f sites2/N2_T_R85_I_$X/output/$f || bad="$bad $f"; done; echo "A vs $X: $n files, differing:${bad:- none}"; done
python3 -c "import time; print('WALL=%.2f' % (time.time()-$t2))" > out/N2_T_R85_I_cmp.time
echo "RMODE used $($LG) / 0.03"; echo RUNDONE_I85
