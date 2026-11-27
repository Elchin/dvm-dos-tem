#!/bin/bash
# CNEVENA (section 48): one K3P2 pair (Toolik-prod sp200, mode 3 + NORG + n_safetynet_conserve=2, binP29CS2, same
# config as section 45 CS2_K3P2), A = current CMT06 cnevena, B = CMT06 cnevena 0 in the site parameter COPY. New site
# dirs + new restart copies (mk_norg.py tlk), fresh outputs; per-PFT/per-part output-spec copy. Hard cap 0.02 core-h.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CS2; M=src/norg/mk_norg.py; MP=src/norg/mkpar.py; LG=src/cnevena/ledgerCNV.py; CAP=0.02
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && NSBAL_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
echo "start left $(left)s"
# continuation: site dirs + norg already made by runCNV.sh (first mk_cnv.py pass failed on the "//cnevena" comment format before any edit to B; A spec already set)
python3 src/cnevena/mk_cnv.py CNV_B zero || exit 3
echo "== param copies A vs B"; diff sites2/N2_T_CNV_A/params sites2/N2_T_CNV_B/params
echo "== A params vs CS2_K3P2 params"; diff -r -q sites2/N2_T_CNV_A/params sites2/N2_T_CS2_K3P2/params && echo same
echo "== config A vs CS2"; diff <(sed "s/CNV_A/X/g" sites2/N2_T_CNV_A/config.js) <(sed "s/CS2_K3P2/X/g" sites2/N2_T_CS2_K3P2/config.js) && echo "same apart from dir"
diff <(sed "s/CNV_A/X/g" sites2/N2_T_CNV_A/config.js) <(sed "s/CNV_B/X/g" sites2/N2_T_CNV_B/config.js) && echo "A,B configs same apart from dir"
cmp sites2/N2_T_CNV_A/restart_in/restart-eq.nc sites2/N2_T_CS2_K3P2/restart_in/restart-eq.nc && cmp sites2/N2_T_CNV_B/restart_in/restart-eq.nc sites2/N2_T_CS2_K3P2/restart_in/restart-eq.nc && echo "restart_in copies identical to CS2 start"
l=$(( $(left) / 2 - 4 )); [ $l -ge 40 ] || { echo "SKIP pair (left $(left)s)"; exit 0; }
( rs sites2/N2_T_CNV_A $l ) & ( rs sites2/N2_T_CNV_B $l ) & wait
for a in CNV_A CNV_B; do tail -2 sites2/N2_T_$a/run.log; cat out/N2_T_$a.time; done
python3 $LG --append "CNEVENA K3P2 pair sp200 A=current CMT06 cnevena, B=0 (param copy) (binP29CS2)" > /dev/null; echo "used $(python3 $LG)"; echo CNVDONE
