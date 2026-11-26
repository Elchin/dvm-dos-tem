#!/bin/bash
# TOOLIK_C Hg re-score of a set (no runs). Alias name N = TCK_<SET>: TVC / HPC symlink the T3K runs (Toolik-only C change,
# TVC / HPC inputs and params unchanged), Toolik proxy / fen symlink sites2/TC_<SET>_Cp / _Cf (or T3K's for TCref).
# Symlinks under out/ are not counted by src/ledger.py (rglob does not follow them; checked). Then the T3K pipeline:
# an2.sh, m2/an_m2.py, doc/an_doc.py, reem/scoreR.py (9 scored bands + report-only), MeHg 7 primaries (t3/plots_t3 MB).
# usage: scoreTC.sh SET   (SET = ref -> T3K reference through the same aliases)
cd /home/ejafarov/tem-dev/hg_t2; S=$1; N=TCK_$S
for c in TVC HPC; do [ -e out/${N}_${c}_Warming_nfeed ] || ln -s $PWD/out/T3K_${c}_Warming_nfeed out/${N}_${c}_Warming_nfeed; done
if [ "$S" = ref ]; then P=$PWD/sites2/T3K_proxy_tr; F=$PWD/sites2/T3K_ch4_tr; else P=$PWD/sites2/TC_${S}_Cp; F=$PWD/sites2/TC_${S}_Cf; fi
[ -e sites2/${N}_proxy_tr ] || ln -s $P sites2/${N}_proxy_tr; [ -d $F ] && { [ -e sites2/${N}_ch4_tr ] || ln -s $F sites2/${N}_ch4_tr; }
mkdir -p an2/toolik_c
bash src/an2.sh $N > /dev/null 2>&1; python3 src/m2/an_m2.py $N > an2/s2/$N.json 2> an2/s2/$N.err
python3 src/doc/an_doc.py $N > an2/r/doc_$N.json 2> an2/r/doc_$N.err
python3 src/reem/scoreR.py $N > an2/toolik_c/score9_$N.txt 2>&1
python3 - $N <<'PY' > an2/toolik_c/mehg7_$N.json
import json, sys
N = sys.argv[1]; d = json.load(open(f'an2/s2/{N}.json'))[N]
MB = (("TVC %MeHg", .56, .84), ("HPC %MeHg", .08, .12), ("ratio", 4.67, 10.5), ("fen %MeHg", 1.6, 2.4), ("HPC exp MayOct", 2, 50), ("TVC exp MayOct", 2, 50), ("TLK fen exp", 2, 50))
t, h = d["TVC"], d["HPC"]; f = d.get("TLK_ch4")
v = [t["pct_act"], h["pct_act"], t["pct_act"] / h["pct_act"], f["pct_act"] if f else None, h["MEHGEXP_ng_MayOct"], t["MEHGEXP_ng_MayOct"], f["MEHGEXP_ng_MayOct"] if f else None]
r = {n: [None if x is None else round(x, 4), x is not None and lo <= x <= hi, [lo, hi]] for (n, lo, hi), x in zip(MB, v)}
print(json.dumps({'N': N, 'mehg7': sum(x[1] for x in r.values()), 'crit': r, 'TLK_proxy_pct_act': d['TLK_proxy'].get('pct_act')}, indent=1))
PY
cat an2/toolik_c/score9_$N.txt; python3 -c "import json;d=json.load(open('an2/toolik_c/mehg7_$N.json'));print(d['N'],'MeHg',d['mehg7'],'/7',{k:v[0] for k,v in d['crit'].items()})"
