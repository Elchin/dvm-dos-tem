#!/bin/bash
# HG_ON_PROD chain 7 (2026-12-16, item 4): W6 warming check of arm (b) (+8 C linear ramp vs present-day control, 75 yr from the
# base 2024 state; hg_t2/src/p6a/mk_w6c.py, same protocol as W6_T3K / W6_FC1R). Bases: HPS (arm (b) on the old D4 restart, as
# proposed in HG_ON_PROD_2026-12-11 section 7 item 4) and HPX (arm (b) on the TVC / HPC re-spun under the new solver). Toolik fen:
# HPQ (production CMT06 + proposal P1, the first production-parameter Toolik with permafrost; hg_t2/src/t3/mk_w6t.py).
# New dirs only (out/W6_*, sites2/W6_*); <= 6 processes at once.
cd /home/ejafarov/tem-dev/hg_t2; B=/home/ejafarov/tem-dev/hg_on_prod/bins/binHP; P=/home/ejafarov/tem-dev/hg_on_prod
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
L() { echo "- $(date '+%F %H:%M %Z') $*" >> $P/PROGRESS.md; }
one() { local d=$1; t0=$(date +%s)
  (cd $d && env -i PATH=/usr/bin:/bin HOME=/tmp LD_LIBRARY_PATH=$REG_LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LANG=C \
     $B -p 0 -e 0 -s 0 -t 0 -n 75 -f config/config.js -l disabled --no-output-cleanup < /dev/null > run.log 2>&1; echo "EXIT_CODE=$? SEC=$(( $(date +%s) - t0 ))" >> run.log); }
tlk() { local N=$1 s=$2; python3 src/t3/mk_w6t.py $N ch4 $s >> $P/logs/w6_mk.log 2>&1 || exit 3
  (cd sites2/W6_${N}_ch4_$s && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LD_LIBRARY_PATH=$REG_LD_LIBRARY_PATH $B -f config.js -l fatal -p 0 -e 0 -s 0 -t 0 -n 75 > run.log 2>&1; echo EXIT=$? >> run.log); }
L "HP chain C7 (W6) start (bin $(md5sum $B | cut -c1-8))"
for N in HPS HPX; do for s in TVC HPC; do for c in ctl w8; do python3 src/p6a/mk_w6c.py $N $s $c >> $P/logs/w6_mk.log 2>&1 || exit 3; done; done; done
one out/W6_HPS_TVC_ctl & one out/W6_HPS_TVC_w8 & one out/W6_HPS_HPC_ctl & one out/W6_HPS_HPC_w8 & tlk HPQ ctl & tlk HPQ w8 & wait
one out/W6_HPX_TVC_ctl & one out/W6_HPX_TVC_w8 & one out/W6_HPX_HPC_ctl & one out/W6_HPX_HPC_w8 & wait
python3 src/t3/an_w6t.py T3K HPS HPX HPQ > $P/logs/w6_an.json 2> $P/logs/w6_an.err
L "HP chain C7 (W6) done"; echo HPDONE C7
