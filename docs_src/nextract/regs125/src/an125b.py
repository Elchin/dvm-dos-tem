# §125: L4-L6 (layer idx 4-6, mineral) C:N: trajectory, settling, marginal C:N of net accumulation, RI-REF identity, receivers, N shortfall, B2a start-state contrast (existing output; analysis only)
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"], "B2a": ["N2_T_R103_V_A246L46"]}
def rd(s, v):
    a = np.ma.filled(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan
    return a[:, :, 0, 0] if a.ndim == 4 else a[:, 0, 0]
def load(ss):
    C = np.concatenate([sum(np.nan_to_num(rd(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in ss]); return C, np.concatenate([rd(s, "ORGN") for s in ss]), np.concatenate([rd(s, "LAYERTYPE") for s in ss]), np.concatenate([rd(s, "LAYERDZ") for s in ss])
def fit(x, t0=10):
    t = np.arange(1, len(x) + 1, dtype=float); sel = t >= t0; tt, xx = t[sel], x[sel]; up = xx[-1] >= xx[0]; best = None
    for A in (np.arange(xx.max() + 0.2, 600, 0.2) if up else np.arange(xx.min() - 0.2, 1.0, -0.2)):
        y = np.log(np.abs(A - xx)); b, a0 = np.polyfit(tt, y, 1)
        if b >= 0: continue
        pred = A - (1 if up else -1) * np.exp(a0 + b * tt); sse = float(((pred - xx) ** 2).sum())
        if best is None or sse < best[0]: best = (sse, A, -1 / b, float(np.sqrt(sse / len(xx))))
    return None if best is None else dict(A=float(best[1]), tau=float(best[2]), rmse=best[3])
D = {k: load(v) for k, v in CH.items()}; out = {}
L = [4, 5, 6]
for arm in ("RI", "REF", "B2a"):
    C, N, T, Z = D[arm]; cn = C / N
    print("=====", arm, "types y300 idx0-11", list(np.nan_to_num(T[299, :12], nan=-1).astype(int)), "dz", np.round(Z[299, :12], 3))
    o = {}
    idx = L if arm != "B2a" else [i for i in range(1, 12) if T[299, i] >= 2][:6]
    for i in idx:
        x = cn[:, i]; w = lambda a, b: float(np.nanmean(x[a:b]))
        rec = dict(type=int(T[299, i]), cn_y1=w(0, 10), cn_y100=w(95, 105), cn_y200=w(195, 205), cn_y250=w(245, 255), cn_y300=w(290, 300))
        t = np.arange(200, 300); m = ~np.isnan(x[200:300])
        rec["cn_slope_pct100_y201_300"] = float(np.polyfit(t[m], x[200:300][m], 1)[0] * 100 * 100 / np.nanmean(x[200:300]))
        dC = np.polyfit(t, C[200:300, i], 1)[0]; dN = np.polyfit(t, N[200:300, i], 1)[0]
        rec.update(dC_per_yr=float(dC), dN_per_yr=float(dN), marginal_CN=float(dC / dN) if dN != 0 else None, C=float(np.nanmean(C[290:300, i])), N=float(np.nanmean(N[290:300, i])))
        rec["fit_all"] = fit(x); rec["fit_last150"] = fit(x[150:], 1)
        o[f"idx{i}"] = rec
        print(" idx%d type %d CN y1 %.1f y100 %.1f y200 %.1f y300 %.1f | slope %%/100yr %.1f | dC %.3f dN %.4f g/yr marginal C:N %s | C %.0f N %.1f | fit %s | fit150+ %s" % (i, rec["type"], rec["cn_y1"], rec["cn_y100"], rec["cn_y200"], rec["cn_y300"], rec["cn_slope_pct100_y201_300"], dC, dN, None if rec["marginal_CN"] is None else round(rec["marginal_CN"], 1), rec["C"], rec["N"], {k: round(v, 1) for k, v in (rec["fit_all"] or {}).items()}, {k: round(v, 1) for k, v in (rec["fit_last150"] or {}).items()}))
    out[arm] = o
# RI - REF per layer identity
C1, N1, T1, Z1 = D["RI"]; C0, N0, _, _ = D["REF"]; idf = {}
for i in (1, 2, 3, 4, 5, 6, 7, 8, 9):
    r = {}
    for y in (1, 50, 100, 200, 300):
        a = slice(max(0, y - 5), min(300, y + 5)); dc = float(np.nanmean(C1[a, i] - C0[a, i])); dn = float(np.nanmean(N1[a, i] - N0[a, i])); r[y] = (dc, dn, dc / dn if abs(dn) > 1e-9 else None)
    idf[f"idx{i}"] = r; print("RI-REF idx%d (dC,dN,dC/dN) at y1/50/100/200/300:" % i, [(round(r[y][0]), round(r[y][1], 1), None if r[y][2] is None else round(r[y][2], 1)) for y in r])
out["RI_minus_REF"] = idf
# receivers: ALD gate
ald = np.concatenate([rd(s, "ALD") for s in CH["RI"]]); zg = np.maximum.accumulate(np.nan_to_num(ald)); zprev = np.concatenate([[0], np.nan_to_num(ald)[:-1]]); zg = np.maximum(zg, zprev)
print("ALD RI y1/100/200/300:", [round(float(np.nanmean(ald[a:a + 10])), 3) for a in (0, 90, 190, 290)], "max", float(np.nanmax(ald)), "zgate y300", float(zg[299]))
for y in (0, 100, 299):
    dz = np.nan_to_num(Z1[y, :12]); z = np.concatenate([[0], np.cumsum(dz)[:-1]]); T_ = T1[y, :12]; ml = 5.2; w = np.zeros(12); left = ml
    for il in range(12):
        if T_[il] != 3: continue
        th = min(dz[il], left); left -= th; w[il] = max(0, min(zg[y] - z[il], th))
    print("  receivers weights y%d (zgate %.3f) idx4-8:" % (y + 1, zg[y]), np.round(w / w.sum(), 3)[4:9] if w.sum() > 0 else w[4:9], "f", float(w.sum() / ml))
    out.setdefault("receivers", {})[y + 1] = dict(zgate=float(zg[y]), w=(w / w.sum()).tolist() if w.sum() > 0 else [0] * 12)
# N shortfall to put L4-L6 (and all mineral) at 21 (Koyama 18.9-22.5)
for arm in ("RI", "REF"):
    C, N, T, Z = D[arm]; c = np.nanmean(C[290:300], 0); n = np.nanmean(N[290:300], 0); t = np.nanmean(T[290:300], 0)
    mi = np.where(t >= 3)[0]; r = {}
    for nm, ii in (("L4-6", [4, 5, 6]), ("L4-9", [4, 5, 6, 7, 8, 9]), ("mineral_all", list(mi)), ("column", list(range(1, 22)))):
        ii = [i for i in ii if np.isfinite(c[i]) and np.isfinite(n[i])]; cc = float(c[ii].sum()); nn = float(n[ii].sum())
        r[nm] = dict(C=cc, N=nn, CN=cc / nn, N_for_21=cc / 21, shortfall=cc / 21 - nn, shortfall_19=cc / 18.9 - nn, shortfall_225=cc / 22.5 - nn)
    out["shortfall_" + arm] = r; print(arm, {k: {a: round(b, 1) for a, b in v.items()} for k, v in r.items()})
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
