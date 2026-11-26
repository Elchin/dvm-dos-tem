#!/bin/bash
# TOOLIK_N: (1) nf0 = X3 fl0.03 (params_tc/ctl) with nfeed false in eq / sp / tr, same path as TC_ctl (fresh pr 100 + eq 1000 ->
# sp 15 + tr 75 proxy, T3K Hg ms); (3a) sp 200 continuations from NEW copies of TC_b4f1_A restart-eq, bnf_asym 0.6, fnloss
# 0.01 (s01, same-path reference) / 0.1 / 0.2 / 0.3 (kit n_drift path: restart-eq vs restart-sp over sp 200);
# (3b) b4f30 = fresh pr 100 + eq 1000 + sp/tr at bnf_asym 0.6 + fnloss 0.3 (equilibrium answer). <= 4 processes per batch.
cd /home/ejafarov/tem-dev/hg_t2; source src/toolik_c/hgms.sh
for v in 10:0.1 20:0.2 30:0.3; do python3 src/toolik_c/mkparams_tc.py fnl${v%%:*} "{\"cmt_bgcsoil.txt\": {\"fnloss\": ${v#*:}}}" || exit 3; done
python3 src/toolik_c/mk_tcc.py nf0 ctl "{}" "$HG" && python3 src/toolik_c/mk_tcn.py nf0 nf0 || exit 3
python3 src/toolik_c/mk_tcc.py b4f30 fnl30 "{\"bnf_asym\": 0.60}" "$HG" || exit 3
for s in s01:fnl01 s10:fnl10 s20:fnl20 s30:fnl30; do python3 src/toolik_c/mk_tcn.py spc ${s%%:*} ${s#*:} || exit 3; done
bash src/toolik_c/runTN.sh N1 "cap 0.28 N1" "set1 nf0 & set1 b4f30 & S s01 & S s10 & wait" "S s20 & S s30 & wait" || exit $?
echo N1CHAINDONE
