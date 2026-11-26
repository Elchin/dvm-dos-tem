#!/bin/bash
# FCONN F-P1b: verification of the offline f_ref rescale (fcfit.py FC1, fit to the T3K THg + MeHg exports in log space):
# FC1R = b 1.0, f_ref 0.493; FCH = b 0.5, f_ref 0.502 (offline b scan: b 0.5 fits better, J 0.029 vs 0.047, and keeps the organic
# May-Jun share nearer the 0.35-0.60 goal). Sequential full variants (4 processes each). Cap 0.60 (ledgerFC2.py).
cd /home/ejafarov/tem-dev/hg_t2
(FR=0.493; source src/fconn/kms.sh; bash src/fconn/runFC2.sh FP1b "var FC1R '$K, \"hg_t2_fconn_trait\": 1, \"hg_fconn_mode\": 1, \"hg_fconn_b\": 1.0'") || exit $?
bash src/fconn/fcscore.sh FC1R
(FR=0.502; source src/fconn/kms.sh; bash src/fconn/runFC2.sh FP1c "var FCH '$K, \"hg_t2_fconn_trait\": 1, \"hg_fconn_mode\": 1, \"hg_fconn_b\": 0.5'") || exit $?
bash src/fconn/fcscore.sh FCH
echo FP1bDONE
