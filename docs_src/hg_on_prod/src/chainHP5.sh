#!/bin/bash
# HG_ON_PROD chain 5 (2026-12-16, items 2-3): T3K unrefitted on the science switches with TVC / HPC RE-SPUN under the new solver
# (cs/sites_d4sci: restart0 = respin/CASE final restart-sc, d4sci_spin.py). HPX = re-spun TVC/HPC + k2 Toolik with the science
# switches (as HPK); HPQ = re-spun TVC/HPC + science-config Toolik with production parameters + the CMT06 proposal P1
# (snwdenmax 300, nfactor(w) 0.8 on the parameter COPIES) from a COPY of the k2 restart-sp (as HPR).
cd /home/ejafarov/tem-dev/hg_t2; K=$(cat /home/ejafarov/tem-dev/hg_on_prod/src/T3K.ms); SCI=$(cat /home/ejafarov/tem-dev/hg_on_prod/src/SCI_tvchpc.json)
P1='{"cmt_envground.txt:nfactor(w)": 0.8, "cmt_dimground.txt:snwdenmax": 300}'
export K SCI P1 SRC_CS=/home/ejafarov/tem-dev/hg_on_prod/cs/sites_d4sci
bash /home/ejafarov/tem-dev/hg_on_prod/src/runHP.sh C5 'var HPX "$K" --sci "$SCI" --scitk' 'var HPQ "$K" --sci "$SCI" --prodrestart --tkpar "$P1"'
python3 src/reem/scoreR.py T3K HPS HPX HPQ > /home/ejafarov/tem-dev/hg_on_prod/logs/score9_c5.txt 2>&1; python3 src/doc2/crit_mehg.py T3K HPS HPX HPQ > /home/ejafarov/tem-dev/hg_on_prod/logs/mehg7_c5.txt 2>&1
