#!/bin/bash
# 2026-12-16 D5 default check (binHPD6 = feat/hg-on-prod + hg_t2_mehg_preset default 2):
#  (1) Hg-off: Toolik science config stage A (hg_tracer 0, pr 10 + eq 50) and one TVC re-spin segment (Hg off, sci switches): new vs old output
#  (2) explicit preset 1 + T3K keys (arm a protocol): HPA6 vs HPA (cmp_m5)
#  (3) absent key: HPD Toolik proxy + ch4 with the hg_t2_mehg_preset line removed, binHPD6, vs HPD (explicit 2)
set -u; P=/home/ejafarov/tem-dev/hg_on_prod; T2=/home/ejafarov/tem-dev/hg_t2; B=$P/bins/binHPD6; C=$P/d6chk; mkdir -p $C
export LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
cpd() { local s=$1 d=$2; mkdir -p $d/output; cp -r $s/params $d/; cp $s/spec.csv $d/; [ -d $s/restart_in ] && cp -r $s/restart_in $d/; sed "s|$3|$4|g" $s/config.js > $d/config.js; }
# (1a) Toolik stage A, Hg off
cpd $T2/sites2/HPS_proxy_A $C/OFF_proxy_A $T2/sites2/HPS_proxy_ $C/OFF_proxy_
(cd $C/OFF_proxy_A && $B -f config.js -l fatal -p 10 -e 50 -s 0 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log) &
# (1b) TVC re-spin segment 1, Hg off (stage copy + same config, restart = the case restart0)
S=$P/respin/TVC_Warming_nfeed/seg001; mkdir -p $C/OFF_tvc; cp -r $S/config $S/input $S/parameters $C/OFF_tvc/; mkdir -p $C/OFF_tvc/output
cp $T2/cs/sites_d4/TVC_Warming_nfeed/restart0.nc $C/OFF_tvc/output/restart-tr.nc; sed -i "s|$S|$C/OFF_tvc|g" $C/OFF_tvc/config/config.js
(cd $C/OFF_tvc && env -i PATH=/usr/bin:/bin HOME=/tmp LD_LIBRARY_PATH=$LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LANG=C $B -p 0 -e 0 -s 0 -t 0 -n 20 -f config/config.js -l disabled --no-output-cleanup < /dev/null > run.log 2>&1; echo EXIT=$? >> run.log) &
# (3) absent key, Toolik
for k in proxy ch4; do for st in sp tr; do cpd $T2/sites2/HPD_${k}_$st $C/DF_${k}_$st $T2/sites2/HPD_${k}_ $C/DF_${k}_; sed -i '/"hg_t2_mehg_preset"/d' $C/DF_${k}_$st/config.js; done
  ( cd $C/DF_${k}_sp && $B -f config.js -l fatal -p 0 -e 0 -s 15 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log; cd $C/DF_${k}_tr && $B -f config.js -l fatal -p 0 -e 0 -s 0 -t 75 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ) & done
wait
# (2) explicit: HPA6
cd $T2; K=$(cat $P/src/T3K.ms); export K BINP=$B; bash $P/src/runHP.sh C8 'var HPA6 "$K"' > $C/hpa6.log 2>&1
python3 src/m5/cmp_m5.py HPA HPA6 > $C/cmp_HPA_HPA6.txt 2>&1
X=$P/wt/docs_src/hg_on_prod/src/cmpdir.py
{ grep -h EXIT $C/*/run.log | sort | uniq -c
  python3 $X $C/OFF_proxy_A/output $T2/sites2/HPS_proxy_A/output
  python3 $X $C/OFF_tvc/output $S/output
  for k in proxy ch4; do for st in sp tr; do python3 $X $C/DF_${k}_$st/output $T2/sites2/HPD_${k}_$st/output; grep -c hg_t2_mehg_preset $C/DF_${k}_$st/config.js; done; done
  tail -1 $C/cmp_HPA_HPA6.txt; } > $C/summary.txt 2>&1
echo D6CHKDONE
