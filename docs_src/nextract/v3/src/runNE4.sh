#!/bin/bash
# NEXTRACT3: HPC/TVC confirmation of n_uptake_shared_cap=2 + floor fix (46bf3441; prod copy binP29SC3). Hard cap 0.15 core-h.
# batch 1 = V3 (no G2, priority), batch 2 = V3G2 if budget allows. <= 4 processes. New case copies (cs_ne2/V3*, new restarts made in-run).
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29SC3; H=$T/wt/tests/regression; M=src/nextract2/mk_ne2.py; LG=src/nextract3/ledgerNE3.py
L() { echo "- $(date -u "+%F %H:%M UTC") $* usedN3=$(python3 $LG)" >> PROGRESS.md; }
cap() { u=$(python3 $LG); python3 -c "import sys; sys.exit(0 if $u+$1 <= 0.15 else 1)" || { echo "STOP cap: used $u + est $1 > 0.15 before $2"; L "NEXTRACT3 STOP cap before $2"; return 1; }; }
NF="HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed"
L "NEXTRACT3 start (binP29SC3 $(md5sum < $BP | cut -c1-8))"
batch() { local A=$1; shift; J=out/N3_jobs_$A.txt; : > $J
  for c in $NF; do python3 $M prod $A $c "$@" > /dev/null || exit 3; echo "$BP $T/cs_ne2/$A/$c $T/out/N3_$A/$c" >> $J; done
  xargs -P 4 -L 1 python3 $H/run_case.py < $J > out/N3_runs_$A.log 2>&1; }
# est per batch: 4 cases x ~31 s (v2 timings) = 0.035 core-h; margin x1.6
if cap 0.056 "V3"; then batch V3 soil_giveup_diag=1 n_uptake_shared_cap=2; python3 $LG --append "V3: HPC/TVC 4 nfeed, cap2 + floor fix" > /dev/null; fi
if cap 0.056 "V3G2"; then batch V3G2 soil_giveup_diag=1 n_uptake_shared_cap=2 soil_giveup_retry=1; python3 $LG --append "V3G2: HPC/TVC 4 nfeed, cap2 + floor fix + G2" > /dev/null; fi
L "NEXTRACT3 done"; echo N3DONE
