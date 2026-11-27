#!/bin/bash
# NEXTRACT runs on copies, production binary bins/bin_base (29f26b5d, md5 452bcca8), <= 4 cores, NCYCLE cap 0.45.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; B=/home/ejafarov/tem-dev/bins/bin_base; H=$T/wt/tests/regression
U=$(python3 src/nextract/ledgerNX.py); EST=0.125
python3 -c "import sys; sys.exit(0 if $U+$EST <= 0.45 else 1)" || { echo "STOP cap: $U + $EST > 0.45"; exit 9; }
echo "- $(date -u '+%F %H:%M UTC') NEXTRACT chain start (bin $(md5sum < $B | cut -c1-8)) usedNC=$U" >> PROGRESS.md
P=src/nextract/mk_nx.py; J=$T/out/NX_jobs.txt; : > $J
for c in HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed; do python3 $P prod D $c soil_giveup_diag=1 >/dev/null || exit 3; echo "$B $T/cs_nx/D/$c $T/out/NX_D/$c" >> $J; done
for c in HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed; do
  python3 $P prod G1 $c soil_giveup_diag=1 n_extract_limiter=1 >/dev/null || exit 3; echo "$B $T/cs_nx/G1/$c $T/out/NX_G1/$c" >> $J
  python3 $P prod G2 $c soil_giveup_diag=1 soil_giveup_retry=1 >/dev/null || exit 3; echo "$B $T/cs_nx/G2/$c $T/out/NX_G2/$c" >> $J
done
for a in D G1 G2; do case $a in D) x="";; G1) x="n_extract_limiter=1";; G2) x="soil_giveup_retry=1";; esac
  python3 $P tlk $a soil_giveup_diag=1 soil_negpool_fix=1 $x >/dev/null || exit 3; done
tl() { d=sites2/NX_T_$1; t0=$(date +%s); ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 900 $B -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > out/NX_T_$1.time; }
export -f tl; export B T
( xargs -P 4 -L 1 python3 $H/run_case.py < $J > out/NX_runs.log 2>&1; true ) &
wait
for a in D G1 G2; do tl $a & done; wait
python3 src/nextract/ledgerNX.py --append "chain NX (prod D x3, G1 x4, G2 x4 + Toolik-prod D/G1/G2 sp200; bin_base 29f26b5d)" > /dev/null
echo "- $(date -u '+%F %H:%M UTC') NEXTRACT chain done usedNC=$(python3 src/nextract/ledgerNX.py)" >> PROGRESS.md; echo NXDONE
