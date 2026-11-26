#!/bin/bash
# FCONN F-P2 verification + F-P3 warming.
# F-P2: one verification set at the LOSO-worst f_ref (Toolik held out: secant fit on TVC + HPC gives f_ref 0.533, b 1; fcfit2.py
#   FC1 0.582 FC1R 0.493 predicts fen MeHg export 51.6 > 50): FCLW.
# F-P3: W6 +8 C ramp vs control (75 yr from the base 2024 / 1975 state) for the pick FC1R (b 1, f_ref 0.493): TVC / HPC ctl + w8
#   (mk_w6c.py: copy of the base restart-sc), Toolik fen ctl + w8 (mk_w6t.py: copy of the base tr restart). Compared with W6_T3K.
cd /home/ejafarov/tem-dev/hg_t2; PY=/home/ejafarov/miniconda3/envs/merge_env/bin/python; export PY
(FR=0.533; source src/fconn/kms.sh; bash src/fconn/runFC2.sh FP2 "var FCLW '$K, \"hg_t2_fconn_trait\": 1, \"hg_fconn_mode\": 1, \"hg_fconn_b\": 1.0'") || exit $?
bash src/fconn/fcscore.sh FCLW
WT="cap 0.03 W6T_FC1R; for s in ctl w8; do \$PY src/t3/mk_w6t.py FC1R ch4 \$s >> out_W6.log 2>&1 || exit 3; ( t0=\$(date +%s); cd sites2/W6_FC1R_ch4_\$s && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \$B -f config.js -l fatal -p 0 -e 0 -s 0 -t 0 -n 75 > run.log 2>&1; echo EXIT=\$? >> run.log; echo WALL=\$(( \$(date +%s) - t0 )) > \$T/out/W6_FC1R_tlk_ch4_\$s.time ) & done; wait; L \"W6 FC1R Toolik ch4 ctl w8 done\""
bash src/fconn/runFC2.sh FP3 "cap 0.08 FP3" "warm FC1R \"TVC ctl\" \"TVC w8\" \"HPC ctl\" \"HPC w8\"" "$WT" || exit $?
$PY src/t3/an_w6t.py T3K FC1R > an2/fconn/w6_FC1R_T3K.json 2> an2/fconn/w6_FC1R_T3K.err
echo FP23DONE
