#!/bin/bash
# NLOSS identities: binNL1 (e79d188d) switch absent vs the T3K runs (binT3) with the T3K settings K (copied from src/fconn/chainFC.sh);
# (NLA0 = run with the wrong settings string "" -> void, kept, counted in the ledger). Then Hg-off 8-case prod identity (prodNL.sh NLP).
cd /home/ejafarov/tem-dev/hg_t2; D4=$(cat src/doc2/D4V1.ms)
B2F="$D4, \"hg_doc_c_loss\": 1, \"hg_t2_doc_hglim\": 1, \"hg_doc_kdoc\": 4, \"hg_t2_ev_light\": 1, \"hg_ev_wl\": 1.0, \"hg_fd\": 0.215, \"hg_t2_ev_diff\": 1, \"hg_t2_ev_diff_thaw\": 1"
K="$B2F, \"hg_t3\": 1, \"hg_t3_closure\": 1, \"hg_t2_k_meth_proxy\": 99.97, \"hg_t2_k_meth_ch4\": 6324"
bash src/nloss/runNL2.sh ID1 "var NLA1 '$K'" "idm NLA1 T3K" || exit $?
u=$(python3 src/nloss/ledgerNL.py); python3 -c "import sys; sys.exit(0 if $u + 0.075 <= 0.30 else 1)" || { echo "STOP cap before prod: $u"; exit 9; }
bash src/nloss/prodNL.sh NLP; python3 src/nloss/ledgerNL.py --append "prod identity NLP" > /dev/null; echo CHAINDONE
