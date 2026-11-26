#!/bin/bash
# TOOLIK_C TC-P1: one-lever screen, fresh spin-up (A pr 100 + eq 1000, Hg off) -> T3K sp 15 + tr 75, proxy driver.
# Sets: ctl (X3 fl0.03 as is, same path), bnf2 / bnf4 (bnf_asym 0.30 / 0.60), micb05 (micbnup x 0.5), fnl01 (fnloss 0.01),
# sompr03 (kdcsompr x 0.3). <= 4 processes at a time. Cap check: 0.70 before start.
cd /home/ejafarov/tem-dev/hg_t2; source src/toolik_c/hgms.sh
for s in bnf2:ctl:0.30 bnf4:ctl:0.60; do n=${s%%:*}; r=${s#*:}; p=${r%%:*}; v=${r#*:}; python3 src/toolik_c/mk_tcc.py $n $p "{\"bnf_asym\": $v}" "$HG" || exit 3; done
for n in micb05 fnl01 sompr03; do python3 src/toolik_c/mk_tcc.py $n $n "{}" "$HG" || exit 3; done
bash src/toolik_c/runTC.sh P1 "cap 0.70 P1" "set1 ctl & set1 bnf2 & set1 bnf4 & set1 micb05 & wait" "set1 fnl01 & set1 sompr03 & wait" || exit $?
echo P1CHAINDONE
