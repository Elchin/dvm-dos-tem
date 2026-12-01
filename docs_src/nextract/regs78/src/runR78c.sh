#!/bin/bash
# §78 R4 (primary, config as written): CMT06 F1 chain pr100+eq1000+sp200, union build binR78. FA = mode 1 off (A, nimmob_thawshare absent), FB = mode 1 on (B, nimmob_thawshare 1; needs thawfrac_decomp 1, present).
# v2: spec from MNPP_U0 (adds ALD/TLAYER/LAYERTYPE/DEADC/DWDC/RHDWD etc.; v1 had no thermal outputs and was killed at 63 s, counted as x_FAv1/x_FBv1)
# 2 runs in parallel, 1 core each, new sites only. Cap guard: refuses to start if the REGS1 ledger leaves < 0.20 core-h (unit build still to be counted).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; LG=src/init/ledgerR78.py; BN=$T/bins/binR78; S2=$T/sites2
python3 -c "import sys; sys.exit(0 if 0.60-$(python3 $LG) >= 0.19 else 1)" || { echo "SKIP: cap guard"; exit 0; }
python3 src/init/prepR78.py FA --template MNPP_U0 || exit 3
python3 src/init/prepR78.py FB --template MNPP_U0 --set nimmob_thawshare=1 || exit 3
run() { local nm=$1 d=$S2/N2_T_R78_$1 t0=$(date +%s) tf=$T/out/N2_T_R78_$1.time
  [ -e $tf ] && { echo "time file exists $tf"; return 4; }
  ( cd $d && env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 900 $BN -f config.js -l fatal -p 100 -e 1000 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log )
  echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "start $(date -u +%T)"; ( run FA ) & ( run FB ) & wait
for nm in FA FB; do echo "$nm: $(tail -n2 $S2/N2_T_R78_$nm/run.log | tr "\n" " " | cut -c1-160) $(cat out/N2_T_R78_$nm.time)"; done
python3 $LG --append "R4 primary v2 (config as written): CMT06 F1 chain pr100+eq1000+sp200, union binR78, FA mode 1 off, FB nimmob_thawshare 1, 2 parallel runs" > /dev/null
echo "REGS1 used $(python3 $LG) / 0.60 $(date -u +%T)"; echo R4BDONE
