# §132 scan: organic AVLN (ug/g, an102 conversion) for every existing site with AVLN + LAYERDZ + LAYERTYPE output; last min(100,n) years. Read only.
import re, json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
L = (S / "N2_T_R89_C_K/params/cmt_envground.txt").read_text().splitlines(); cur = None; BD = {}
for l in L:
    m = re.match(r"//\s*CMT(\d+)", l)
    if m: cur = int(m.group(1))
    if cur == 6 and "bulkden" in l: BD[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h", 3: "h"}
def ncv(s, v):
    a = nc.Dataset(S / s / "output" / f"{v}_yearly_eq.nc")[v][:]; a = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, float); return a[..., 0, 0]
def cfg(s):
    p = S / s / "output/config_record.js"
    if not p.exists(): p = S / s / "config/config.js"
    if not p.exists(): p = S / s / "config.js"
    try:
        t = p.read_text(); t = re.sub(r"//.*", "", t); return json.loads(t).get("model_settings", {})
    except Exception as e: return None
def one(s):
    A = ncv(s, "AVLN"); Z = ncv(s, "LAYERDZ"); T = ncv(s, "LAYERTYPE"); n = A.shape[0]
    if n < 20: return None
    a, b = max(0, n - 100), n
    am = np.nanmean(A[a:b], 0); zm = np.nanmean(Z[a:b], 0); tt = np.round(np.nanmean(T[a:b], 0)).astype(int)
    org = [i for i in range(1, A.shape[1]) if np.isfinite(zm[i]) and zm[i] > 0 and tt[i] in (1, 2)]
    ugg = sum(am[i] for i in org) / sum(zm[i] * BD[tm[tt[i]]] for i in org) * 1e6
    return n, float(ugg), float(am[0]), float(sum(am[i] for i in org))
res = {}
for d in sorted(p.name for p in S.iterdir()):
    if not ((S / d / "output/AVLN_yearly_eq.nc").exists() and (S / d / "output/LAYERDZ_yearly_eq.nc").exists() and (S / d / "output/LAYERTYPE_yearly_eq.nc").exists()): continue
    try: r = one(d)
    except Exception as e: continue
    if r: res[d] = dict(n=r[0], ugg=r[1], L0=r[2], orgAVLN=r[3], cfg=cfg(d))
json.dump(res, open(sys.argv[1], "w"), default=float)
base = res["N2_T_R89_C_K"]["cfg"] or {}
for d, r in res.items():
    c = r["cfg"] or {}; diff = sorted(k for k in set(c) | set(base) if c.get(k) != base.get(k))
    print("%-22s n=%4d ugg=%.2f L0=%.2f orgAVLN=%.3f ndiff=%d %s" % (d[5:], r["n"], r["ugg"], r["L0"], r["orgAVLN"], len(diff), ",".join(diff[:6])))
