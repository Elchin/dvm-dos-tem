#!/bin/bash
# section 71, runs 2: NT_V1 = validation arm, B6 config pr100+eq700, nimmob_thawshare 1 (thawed-part moisture scalar), diag y0-700, binP71. Counts against NIMTS (cap 0.15).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP71; LG=src/diag/ledgerX.py
n1=$(python3 -c "print(int((0.15-$(python3 $LG NT 0.15 NIMTS))*3600))")
echo "pre-check: NT_V1 est 110 s vs NIMTS left $n1 s (also reserve ~60 s for the unit-test/other)"; [ $n1 -ge 200 ] || { echo "SKIP over cap"; exit 0; }
d=sites2/N2_T_NT_V1; tf=$T/out/N2_T_NT_V1.time; [ -e $tf ] && { echo exists; exit 4; }; t0=$(date +%s)
( cd $d && env CNN_DIAG=1 DIAG_LN_Y0=0 DIAG_LN_Y1=700 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 200 $BN -f config.js -l fatal -p 100 -e 700 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf
python3 $LG NT 0.15 NIMTS --append "run 2: NT_V1 B6 config pr100+eq700 nimmob_thawshare 1 (validation arm), binP71" >/dev/null
echo "NT_V1: $(tail -n1 $d/run.log) $(cat $tf); NIMTS used $(python3 $LG NT 0.15 NIMTS) / 0.15"; echo RUN2DONE
