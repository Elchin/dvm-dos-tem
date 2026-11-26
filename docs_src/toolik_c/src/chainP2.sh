#!/bin/bash
# TOOLIK_C TC-P2: 2 combined candidates (P1: only N supply moved NPP; micbnup x0.5 failed n_drift / safety / closure,
# kdcsompr x0.3 lowered NPP): b4f1 = bnf_asym 0.60 + fnloss 0.01, b2f1 = bnf_asym 0.30 + fnloss 0.01 (params_tc/fnl01).
# Fresh A -> proxy + fen sp/tr; k2-copy starts b4f1k / b2f1k (bistability); fen sp/tr of the fresh control (ctl, for the
# Hg re-score of the fresh path). <= 4 processes per batch. Cap check 0.40 before start.
cd /home/ejafarov/tem-dev/hg_t2; source src/toolik_c/hgms.sh
for s in b4f1:0.60 b2f1:0.30; do n=${s%%:*}; v=${s#*:}
  python3 src/toolik_c/mk_tcc.py $n fnl01 "{\"bnf_asym\": $v}" "$HG" --fen || exit 3
  python3 src/toolik_c/mk_tcc.py ${n}k fnl01 "{\"bnf_asym\": $v}" "$HG" --fen --k2start || exit 3; done
python3 src/toolik_c/mk_tcc.py ctl ctl "{}" "$HG" --fenonly || exit 3
bash src/toolik_c/runTC.sh P2 "cap 0.40 P2" "set1 b4f1 fen & set1 b2f1 fen & wait" "k2s b4f1k fen & k2s b2f1k fen & wait" "BC ctl f" || exit $?
echo P2CHAINDONE
