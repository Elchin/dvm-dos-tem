#!/bin/bash
# HG_ON_PROD chain 6 (2026-12-16, item 5 / D5): identity runs for hg_t2_mehg_preset = 2 (binHPD5 = feat/hg-on-prod + D5).
# HPA5 = arm (a) protocol (explicit T3K keys) on binHPD5 (must be bitwise HPA: default / explicit configs unchanged);
# HPD = arm (a) protocol with hg_t2_mehg_preset 2 and NO explicit T3K keys (must be bitwise HPA).
cd /home/ejafarov/tem-dev/hg_t2; K=$(cat /home/ejafarov/tem-dev/hg_on_prod/src/T3K.ms)
export K BINP=/home/ejafarov/tem-dev/hg_on_prod/bins/binHPD5
bash /home/ejafarov/tem-dev/hg_on_prod/src/runHP.sh C6 'var HPA5 "$K"' 'var HPD "\"hg_t2_mehg_preset\": 2"'
python3 src/m5/cmp_m5.py HPA HPA5 > /home/ejafarov/tem-dev/hg_on_prod/logs/cmp_HPA_HPA5.txt 2>&1; python3 src/m5/cmp_m5.py HPA HPD > /home/ejafarov/tem-dev/hg_on_prod/logs/cmp_HPA_HPD.txt 2>&1
