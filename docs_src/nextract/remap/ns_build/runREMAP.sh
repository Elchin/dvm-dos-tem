#!/bin/bash
# REMAP (section 60) full runs: arms A (layer_n_remap_fix 0) and B (1), K3P2 sp200 from the shared restart-eq (read-only copies), binP29CNN, 2 parallel runs, CNN_DIAG=1.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binP29CNN; LG=src/remap/ledgerREMAP.py; CAP=0.03
left() { python3 -c "print(int(($CAP - $(python3 $LG)) * 3600))"; }
rs() { local d=$1 lim=$2 t0=$(date +%s); local tf=$T/out/$(basename $d).time; [ -e $tf ] && { echo "time file exists $tf"; exit 4; }
       ( cd $d && env CNN_DIAG=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $lim $BN -f config.js -l fatal -p 0 -e 0 -s 200 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); echo WALL=$(( $(date +%s) - t0 )) > $tf; }
for s in N2_T_REMAP_A N2_T_REMAP_B; do [ -e sites2/$s/output/restart-sp.nc ] && { echo "output exists $s"; exit 2; }; done
l=$(( $(left) / 2 - 1 )); echo "left $(left)s limit $l s each, start $(date +%T)"; [ $l -ge 45 ] || { echo "SKIP: limit $l < 45 s (cap)"; exit 0; }
for n in REMAP_A REMAP_B; do ( rs sites2/N2_T_$n $l ) & done; wait
for a in REMAP_A REMAP_B; do tail -n2 sites2/N2_T_$a/run.log | cut -c1-200; cat out/N2_T_$a.time; done
python3 $LG --append "K3P2 sp200 section 53 B config, layer_n_remap_fix 0 (A) vs 1 (B), same restart-eq, layered yearly SOM/ORGN/AVLN + layered monthly NETNMIN (binP29CNN)" > /dev/null; echo "used $(python3 $LG) left $(left)s $(date +%T)"; echo REMAPDONE
