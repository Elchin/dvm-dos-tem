#!/bin/bash
# section 71, runs 1: DP1_R (B6 config, diag on window y0-700, pr100+eq700, binP71 = clean build, all new switches off) = DIAGP1 (cap 0.07); NT_W1, NT_W2 (B6 config pr100+eq45, nimmob_thawshare 1 and 2, diag y0-45) = NIMTS (cap 0.15). 3 cores in parallel. Pre-check vs caps first.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP71; LG=src/diag/ledgerX.py
rs() { local d=$1 lim=$2 pp=$3 ee=$4 y1=$5 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 DIAG_LN_Y0=0 DIAG_LN_Y1=$y1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p $pp -e $ee -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
d1=$(python3 -c "print(int((0.07-$(python3 $LG DP1 0.07 DIAGP1))*3600))"); n1=$(python3 -c "print(int((0.15-$(python3 $LG NT 0.15 NIMTS))*3600))")
echo "pre-check: DP1_R est 100 s vs left $d1 s; NT_W1+W2 est 2 x 25 s vs left $n1 s"; [ $d1 -ge 100 ] && [ $n1 -ge 50 ] || { echo "SKIP over cap"; exit 0; }
l1=$(( d1 - 5 )); [ $l1 -gt 200 ] && l1=200; echo "limits: DP1_R $l1 s, W 60 s; start $(date +%T)"
( rs sites2/N2_T_DP1_R $l1 100 700 700 ) & ( rs sites2/N2_T_NT_W1 60 100 45 45 ) & ( rs sites2/N2_T_NT_W2 60 100 45 45 ) & wait
for n in DP1_R NT_W1 NT_W2; do echo "$n: $(tail -n1 sites2/N2_T_$n/run.log | cut -c1-80) $(cat out/N2_T_$n.time)"; done
python3 $LG DP1 0.07 DIAGP1 --append "run 1: B6 config pr100+eq700 diag_layer_nstate 1 (window y0-700), binP71 (clean build of prod_wt copy + diag + nimmob_thawshare, switches off); includes the two binary-comparison tests" >/dev/null
python3 $LG NT 0.15 NIMTS --append "runs 1: B6 config pr100+eq45: NT_I0 (nimmob_thawshare 0 identity), NT_W1 (mode 1), NT_W2 (mode 2), binP71" >/dev/null
echo "DIAGP1 used $(python3 $LG DP1 0.07 DIAGP1) / 0.07; NIMTS used $(python3 $LG NT 0.15 NIMTS) / 0.15 $(date +%T)"; echo RUN1DONE
