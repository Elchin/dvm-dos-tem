#!/usr/bin/env python3
"""Section 74 WARMTR: time structure of the A1 - F1 differences in the sp200 re-runs (blocks of years): T(0.3-0.7 m) annual / Aug / Dec, and ALD, to separate a transient inherited from the eq restart from a persistent offset."""
import netCDF4 as nc, numpy as np, os, json
S = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
def rd(site, v, per):
    a = np.ma.filled(nc.Dataset(S + f"N2_T_{site}/output/{v}_{per}_sp.nc")[v][:].astype(float), np.nan); a[a < -1e30] = np.nan; return a[..., 0, 0]
D = {}
for k, s in {"F1": "RTF_TD_F1", "A1": "RTF_TD_A1", "A05": "RTF_TD_A05", "M05": "RTF_TD_M05"}.items():
    tl = rd(s, "TLAYER", "monthly").reshape(200, 12, -1); ald = rd(s, "ALD", "yearly"); dz = np.nanmean(rd(s, "LAYERDZ", "yearly")[150:], 0); dp = np.nanmean(rd(s, "LAYERDEPTH", "yearly")[150:], 0)
    sel = [6, 7, 8, 9]; w = dz[sel] / dz[sel].sum()
    D[k] = dict(T=np.nansum(tl[:, :, sel] * w, axis=2), ALD=ald)   # (200, 12)
print("block        |  ALD A1-F1 | annual A1-F1 | Aug | Oct | Dec  || A05-A1 annual | M05-A1 annual")
for a, b in ((0, 1), (1, 5), (5, 30), (30, 100), (100, 150), (150, 200)):
    m = lambda k: D[k]["T"][a:b].mean(0)
    dd = lambda k, r: m(k) - m(r)
    print("years %3d-%3d | %+.3f | %+.3f | %+.3f | %+.3f | %+.3f || %+.3f | %+.3f" % (a, b - 1, D["A1"]["ALD"][a:b].mean() - D["F1"]["ALD"][a:b].mean(), dd("A1", "F1").mean(), dd("A1", "F1")[7], dd("A1", "F1")[9], dd("A1", "F1")[11], dd("A05", "A1").mean(), dd("M05", "A1").mean()))
J = {k: dict(T_annual_by_block={f"{a}-{b-1}": float(D[k]["T"][a:b].mean()) for a, b in ((0, 1), (1, 5), (5, 30), (30, 100), (100, 150), (150, 200))}, ALD_by_block={f"{a}-{b-1}": float(D[k]["ALD"][a:b].mean()) for a, b in ((0, 1), (1, 5), (5, 30), (30, 100), (100, 150), (150, 200))}) for k in D}
json.dump(J, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/td74b.json"), "w"), indent=1)
# monthly profile year 0 (first sp year): Dec T by layer F1 vs A1
