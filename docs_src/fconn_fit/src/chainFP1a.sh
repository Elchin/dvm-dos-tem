#!/bin/bash
# FCONN F-P1a: F2 (hg_t2_fconn_trait 1, mode 1 thaw-path phi, phiref 0.704) with b = 1 at f_ref 0.582 (= hg_f_conn), full variant
# (TVC + HPC sc, Toolik proxy + fen sp 15 + tr 75 from NEW copies of the k2 restart-sp; mk_fc.py). Cap 0.60 (ledgerFC2.py).
cd /home/ejafarov/tem-dev/hg_t2; source src/fconn/kms.sh
bash src/fconn/runFC2.sh FP1a "var FC1 '$K, \"hg_t2_fconn_trait\": 1, \"hg_fconn_mode\": 1, \"hg_fconn_b\": 1.0'" || exit $?
bash src/fconn/fcscore.sh FC1
echo FP1aDONE
