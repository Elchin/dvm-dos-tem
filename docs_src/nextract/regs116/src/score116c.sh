#!/bin/bash
# §116: an116 fit guard (flat/non-monotone layer trajectory -> no attractor, NaN) then an116 scoring + summary + fig220. Booked.
S=~/tem-dev/hg_t2/src/init; T=~/tem-dev/hg_t2; cd $T; D=~/tem-dev/nextract/wt/docs_src/nextract/regs116; t1=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
python3 - <<P
from pathlib import Path
p = Path("$S/an116.py"); t = p.read_text(); old = "    sse, A, tau, x0 = best; "
assert t.count(old) == 1
p.write_text(t.replace(old, '    if best is None: return dict(A=float("nan"), tau=float("nan"), x0=float(xx[0]), rising=bool(up), rmse=float("nan"), exit79_yr=None, slope_last50_per100=float(np.polyfit(t[-50:], x[-50:], 1)[0] * 100))   # §116 guard\n' + old))
P
for w in "50 150" "200 300"; do set -- $w; LAYERS=1,4,4,7 CKSITE=N2_T_R116_T5_K CMT=5 REFSITE=N2_T_R116_T_REF python3 $S/an116.py $D/an116_$2.json $1 $2 RI=N2_T_R116_T_RI 2>&1 | grep -v -i warn | grep -v "return dict" | cut -c1-200; done
python3 $S/fig116.py 2>&1 | grep -v -i warn
cp $S/an116.py $S/fig116.py $S/score116c.sh $D/src/
bash $S/bk116.sh T score2 $t1; cat out/N2_T_R116_*.time | awk -F"[= ]" '{s+=$2} END {print "TOTAL116", s}'
