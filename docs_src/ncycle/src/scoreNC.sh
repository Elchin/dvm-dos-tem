#!/bin/bash
# NCYCLE provisional Hg re-score of an N1 arm (no runs; copy of src/toolik_c/scoreTC.sh). Alias N = TCK_NC<ARM>: TVC / HPC symlink
# the T3K runs (Toolik-only change), Toolik proxy symlinks sites2/NC_<ARM>_C (sp 200 + tr 75 continuation path; no fen run -> the
# 2 fen MeHg criteria are n/a). Then the T3K pipeline: an2.sh, m2/an_m2.py, doc/an_doc.py, reem/scoreR.py, MeHg criteria.
cd /home/ejafarov/tem-dev/hg_t2; S=$1; N=TCK_NC$S
for c in TVC HPC; do [ -e out/${N}_${c}_Warming_nfeed ] || ln -s $PWD/out/T3K_${c}_Warming_nfeed out/${N}_${c}_Warming_nfeed; done
[ -e sites2/${N}_proxy_tr ] || ln -s $PWD/sites2/NC_${S}_C sites2/${N}_proxy_tr
mkdir -p an2/ncycle
bash src/an2.sh $N > /dev/null 2>&1; python3 src/m2/an_m2.py $N > an2/s2/$N.json 2> an2/s2/$N.err
python3 src/doc/an_doc.py $N > an2/r/doc_$N.json 2> an2/r/doc_$N.err
python3 src/reem/scoreR.py $N > an2/ncycle/score9_$N.txt 2>&1
python3 - $N <<'PY' > an2/ncycle/mehg7_$N.json
import json, sys
N = sys.argv[1]; d = json.load(open(f'an2/s2/{N}.json'))[N]
MB = (("TVC %MeHg", .56, .84), ("HPC %MeHg", .08, .12), ("ratio", 4.67, 10.5), ("fen %MeHg", 1.6, 2.4), ("HPC exp MayOct", 2, 50), ("TVC exp MayOct", 2, 50), ("TLK fen exp", 2, 50))
t, h = d["TVC"], d["HPC"]; f = d.get("TLK_ch4")
v = [t["pct_act"], h["pct_act"], t["pct_act"] / h["pct_act"], f["pct_act"] if f else None, h["MEHGEXP_ng_MayOct"], t["MEHGEXP_ng_MayOct"], f["MEHGEXP_ng_MayOct"] if f else None]
r = {n: [None if x is None else round(x, 4), x is not None and lo <= x <= hi, [lo, hi]] for (n, lo, hi), x in zip(MB, v)}
print(json.dumps({'N': N, 'mehg7_scored': sum(x[1] for x in r.values()), 'n_available': sum(x[0] is not None for x in r.values()), 'crit': r, 'TLK_proxy_pct_act': d['TLK_proxy'].get('pct_act'), 'TLK_proxy_MEHGEXP_ng_MayOct': d['TLK_proxy'].get('MEHGEXP_ng_MayOct')}, indent=1))
PY
cat an2/ncycle/score9_$N.txt; python3 -c "import json;d=json.load(open('an2/ncycle/mehg7_$N.json'));print(d['N'],'MeHg',d['mehg7_scored'],'/',d['n_available'],'available', d['TLK_proxy_pct_act'], d['TLK_proxy_MEHGEXP_ng_MayOct'])"
