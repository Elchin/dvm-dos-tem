#!/bin/bash
# NORG (section 42) runs, part 1: T1 identity off, T2a HPC/TVC on without a block, T3 Toolik-prod screen, T5 Toolik-prod
# split-restart agreement. Hard cap 0.20 core-h (ledgerNG.py). <= 4 processes. New case dirs and new restart copies only.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BP=$T/bins/binP29NORG; BP0=$T/bins/binP29NS; BH=$T/bins/binNXNORG; BH0=$T/bins/binNXNS
M0=src/nextract2/mk_ne2.py; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/norg/ledgerNG.py; RC=src/nstarve/run_case_ns.py; CAP=0.20
PB=$T/src/norg/params/cmt_norg.txt
L() { echo "- $(date -u "+%F %H:%M UTC") $* usedNG=$(python3 $LG)" >> PROGRESS.md; }
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
ok() { local l=$(left); [ $l -ge $1 ] || { echo "SKIP $2: needs ${1}s, ${l}s left"; L "NORG SKIP $2 (cap)"; return 1; }; }
rs() { local B=$1 d=$2 a=$3 lim=$4 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $B -f config.js -l fatal $a > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
ID=src/nextract/ident_ne.py
NG="soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 n_org_uptake=1"
mkt() { local arm=$1 ag=$2 ad=$3 af=$4 kn=$5 phi=$6 rp=$7; python3 $MP $T/sites2/N2_T_$arm/norg/cmt_norg.txt $ag $ad $af $kn 2.0 $phi $rp > /dev/null || exit 3; }
L "NORG start (binP29NORG $(md5sum < $BP | cut -c1-8), binNXNORG $(md5sum < $BH | cut -c1-8))"
# ---- T1: identity, n_org_uptake absent (est 50 s) ----
if ok 70 "T1 identity"; then
  for a in NGI0new NGI0old; do python3 $M0 tlk $a soil_giveup_diag=1 soil_negpool_fix=1 > /dev/null || exit 3; done
  for a in NGI3new NGI3old; do python3 $M0 tlk $a soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3; done
  python3 $M0 hg ngi0new "{\"soil_giveup_diag\": 1}" > /dev/null && python3 $M0 hg ngi0old "{\"soil_giveup_diag\": 1}" > /dev/null || exit 3
  python3 $M0 hg ngi3new "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3}" > /dev/null && python3 $M0 hg ngi3old "{\"soil_giveup_diag\": 1, \"n_uptake_shared_cap\": 3}" > /dev/null || exit 3
  A20="-p 0 -e 0 -s 20 -t 0 -n 0"
  ( rs $BP sites2/N2_T_NGI0new "$A20" 30 ) & ( rs $BP0 sites2/N2_T_NGI0old "$A20" 30 ) & ( rs $BP sites2/N2_T_NGI3new "$A20" 30 ) & ( rs $BP0 sites2/N2_T_NGI3old "$A20" 30 ) & wait
  ( rs $BH sites2/N2_ngi0new_S "$A20" 40 ) & ( rs $BH0 sites2/N2_ngi0old_S "$A20" 40 ) & ( rs $BH sites2/N2_ngi3new_S "$A20" 40 ) & ( rs $BH0 sites2/N2_ngi3old_S "$A20" 40 ) & wait
  { for p in "T_NGI0new T_NGI0old" "T_NGI3new T_NGI3old" "ngi0new_S ngi0old_S" "ngi3new_S ngi3old_S"; do set -- $p; python3 $ID sites2/N2_$1/output sites2/N2_$2/output 2>&1 | tail -2; done; } > dataN2/ident_ng.txt
  cat dataN2/ident_ng.txt
fi
# ---- T2a: HPC/TVC with n_org_uptake 1 and the CMT06-only file (CMT01 / CMT51: no block) vs section-40 NS3 (est 4 x 35 s) ----
if ok 160 "T2a HPC/TVC"; then
  J=out/NG_jobs_t2.txt; : > $J
  for c in HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed; do
    python3 $M prod NGT2 $c soil_giveup_diag=1 n_uptake_shared_cap=3 n_org_uptake=1 n_org_param_file=$PB > /dev/null || exit 3; echo "$BP $T/cs_ne2/NGT2/$c $T/out/NG_T2/$c" >> $J; done
  xargs -P 4 -L 1 python3 $RC < $J > out/NG_t2_runs.log 2>&1
  for c in HPC_Warming_nfeed HPC_NoWarming_nfeed TVC_Warming_nfeed TVC_NoWarming_nfeed; do
    python3 $ID out/NG_T2/$c/spin000/output out/NS_NS3/$c/spin000/output out/NG_T2/$c/main/output out/NS_NS3/$c/main/output 2>&1 | tail -3; done > dataN2/ident_ng_t2.txt
  cat dataN2/ident_ng_t2.txt; grep -h "NORG:" out/NG_T2/*/spin000/run.log | sort | uniq -c
fi
# ---- T3: Toolik-prod screen, sp200 from new eq copies (est 7 x 20 s, 4 parallel) ----
if ok 160 "T3 screen"; then
  declare -A S=( [NG_R]="1.0 0.8 0.3 10 0.10 1" [NG_A5]="0.5 0.8 0.3 10 0.10 1" [NG_K3]="1.0 0.8 0.3 3 0.10 1" [NG_A5K3]="0.5 0.8 0.3 3 0.10 1"
                 [NG_RP0]="1.0 0.8 0.3 10 0.10 0" [NG_P05]="1.0 0.8 0.3 10 0.05 1" [NG_K3P2]="1.0 0.8 0.3 3 0.20 1" )
  for a in NG_R NG_A5 NG_K3 NG_A5K3 NG_RP0 NG_P05 NG_K3P2; do
    python3 $M tlk $a $NG n_org_param_file=$T/sites2/N2_T_$a/norg/cmt_norg.txt > /dev/null || exit 3; mkt $a ${S[$a]}; done
  A200="-p 0 -e 0 -s 200 -t 0 -n 0"
  ( rs $BP sites2/N2_T_NG_R "$A200" 90 ) & ( rs $BP sites2/N2_T_NG_A5 "$A200" 90 ) & ( rs $BP sites2/N2_T_NG_K3 "$A200" 90 ) & ( rs $BP sites2/N2_T_NG_A5K3 "$A200" 90 ) & wait
  ( rs $BP sites2/N2_T_NG_RP0 "$A200" 90 ) & ( rs $BP sites2/N2_T_NG_P05 "$A200" 90 ) & ( rs $BP sites2/N2_T_NG_K3P2 "$A200" 90 ) & wait
  for a in NG_R NG_A5 NG_K3 NG_A5K3 NG_RP0 NG_P05 NG_K3P2; do echo "$a $(tail -1 sites2/N2_T_$a/run.log) $(grep -h 'NORG summary' sites2/N2_T_$a/run.log | tail -1 | cut -c1-200)"; done
fi
# ---- T5 (Toolik-prod): sp 120 + 80 from a NEW copy of the 120-yr restart vs continuous 200 (R), and the same for mode 3 alone ----
if ok 80 "T5 Toolik-prod split"; then
  python3 $M tlk NG_R120 $NG n_org_param_file=$T/sites2/N2_T_NG_R120/norg/cmt_norg.txt > /dev/null && mkt NG_R120 1.0 0.8 0.3 10 0.10 1
  python3 $M tlk NG_S120 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
  python3 $M tlk NG_S200 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
  ( rs $BP sites2/N2_T_NG_R120 "-p 0 -e 0 -s 120 -t 0 -n 0" 60 ) & ( rs $BP sites2/N2_T_NG_S120 "-p 0 -e 0 -s 120 -t 0 -n 0" 60 ) & ( rs $BP sites2/N2_T_NG_S200 "-p 0 -e 0 -s 200 -t 0 -n 0" 60 ) & wait
  python3 $M tlk2 NG_R80 N2_T_NG_R120 $NG n_org_param_file=$T/sites2/N2_T_NG_R80/norg/cmt_norg.txt > /dev/null && mkt NG_R80 1.0 0.8 0.3 10 0.10 1
  python3 $M tlk2 NG_S80 N2_T_NG_S120 soil_giveup_diag=1 soil_negpool_fix=1 n_uptake_shared_cap=3 > /dev/null || exit 3
  ( rs $BP sites2/N2_T_NG_R80 "-p 0 -e 0 -s 80 -t 0 -n 0" 60 ) & ( rs $BP sites2/N2_T_NG_S80 "-p 0 -e 0 -s 80 -t 0 -n 0" 60 ) & wait
fi
python3 $LG --append "NORG part 1 (T1 identity off Toolik-prod + Hg sp20; T2a HPC/TVC on, no block; T3 Toolik-prod 7-run screen; T5 Toolik-prod 120+80 split)" > /dev/null
L "NORG part 1 done"; echo "left $(left)s"; echo NGDONE1
