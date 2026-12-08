# §133a: scoring of the item 3 test (arm C paired control vs arm P = + n_avln_pool 1 + n_sink_budget 2), 300 yr from the RI year-300 restart. Gates T1-T8 of §132.
import re, sys, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
L = (S / "N2_T_R89_C_K/params/cmt_envground.txt").read_text().splitlines(); cur = None; BD = {}
for l in L:
    m = re.match(r"//\s*CMT(\d+)", l)
    if m: cur = int(m.group(1))
    if cur == 6 and "bulkden" in l: BD[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h"}
def rd(s, v, mon=False):
    a = nc.Dataset(S / s / "output" / (f"{v}_monthly_eq.nc" if mon else f"{v}_yearly_eq.nc"))[v][:]; a = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, float); a[np.abs(a) > 1e20] = np.nan; return a[..., 0, 0]
WIN = {"y1-10": (0, 10), "y51-100": (50, 100), "y91-100": (90, 100), "y101-200": (100, 200), "y191-200": (190, 200), "y201-300": (200, 300), "y291-300": (290, 300), "y1-300": (0, 300)}
def events(site):
    t = (S / site / "run.log").read_text(); o = {}
    m = re.findall(r"Integrator safety net summary:.*?soil_safetynet_events=(\d+)\s+veg_integrator_giveups=(\d+)", t); o["safetynet_events"] = int(m[-1][0]) if m else None; o["veg_integrator_giveups"] = int(m[-1][1]) if m else None
    m = re.findall(r"NSTARVE summary:.*?veg_giveups_pft=([\d,]+).*?flags_total=(\d+)", t); o["nstarve_giveups"] = sum(int(x) for x in m[-1][0].split(",")) if m else None; o["nstarve_flags"] = int(m[-1][1]) if m else None
    o["exit"] = re.findall(r"EXIT=(\d+)", t)[-1:]; o["fatal_lines"] = len(re.findall(r"(?i)fatal|error", t)); return o
def one(site):
    A = rd(site, "AVLN"); Z = rd(site, "LAYERDZ"); T = rd(site, "LAYERTYPE"); ON = rd(site, "ORGN"); ny = A.shape[0]
    C = sum(np.nan_to_num(rd(site, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    ser, alt, lay = [], [], []
    for y in range(ny):
        org = [i for i in range(1, A.shape[1]) if np.isfinite(Z[y, i]) and Z[y, i] > 0 and round(T[y, i]) in (1, 2)]; ms = [Z[y, i] * BD[tm[int(round(T[y, i]))]] for i in org]
        ser.append(sum(A[y, i] for i in org) / sum(ms) * 1e6); alt.append(sum(A[y, i] for i in org) / (sum(C[y, i] for i in org) / 0.5) * 1e6)
        lay.append([(A[y, i] / (Z[y, i] * BD[tm[int(round(T[y, i]))]]) * 1e6, A[y, i], C[y, i] / ON[y, i]) for i in org[:3]])
    ser = np.array(ser); alt = np.array(alt); lay = np.array(lay)
    gpp = np.nansum(rd(site, "GPP", True).reshape(ny * 12, -1), axis=1).reshape(ny, 12).sum(1)
    npp = np.nansum(rd(site, "NPP", True).reshape(ny * 12, -1), axis=1).reshape(ny, 12).sum(1)
    sm = lambda v: np.nansum(rd(site, v).reshape(ny, -1), axis=1)
    nin, nlost, don = sm("NINPUT"), sm("NLOST"), sm("DONLOST"); st, lab, orgu = sm("NUPTAKEST"), sm("NUPTAKELAB"), sm("NUPTAKEORG")
    ald = rd(site, "ALD").reshape(ny, -1)[:, 0]; sh, dp = rd(site, "SHLWC").reshape(ny, -1)[:, 0], rd(site, "DEEPC").reshape(ny, -1)[:, 0]
    okz = np.isfinite(Z) & (Z > 0); orgN = np.sum(np.where(np.isin(T, [0, 1, 2]) & okz, np.nan_to_num(ON), 0.0), axis=1); cnorg = (sh + dp) / orgN
    bg = pd.read_csv(S / site / "output/bageq_layer.csv"); bg = bg[bg.stage == "eq"]
    V = g.load([site]); o = {"ny": ny, "events": events(site), "series_ugg": ser.tolist(), "series_ugg_alt": alt.tolist(), "series_npp": npp.tolist(), "series_gpp": gpp.tolist(), "series_st": st.tolist(), "series_lab": lab.tolist(), "series_org": orgu.tolist(), "series_cnorg": cnorg.tolist(), "series_ald": ald.tolist(), "series_din": (nlost - don).tolist(), "series_L": lay[:, :, 0].tolist()}
    for k, (a, b) in WIN.items():
        w = {"ugg": float(ser[a:b].mean()), "ugg_sd": float(ser[a:b].std(ddof=1)) if b - a > 1 else None, "ugg_min": float(ser[a:b].min()), "ugg_max": float(ser[a:b].max()), "ugg_alt": float(alt[a:b].mean()),
             "L1": float(lay[a:b, 0, 0].mean()), "L2": float(lay[a:b, 1, 0].mean()), "L3": float(lay[a:b, 2, 0].mean()), "AVLN_org": float(lay[a:b, :, 1].sum(1).mean()), "CN_L1": float(lay[a:b, 0, 2].mean()), "CN_L2": float(lay[a:b, 1, 2].mean()), "CN_L3": float(lay[a:b, 2, 2].mean()),
             "NPP": float(npp[a:b].mean()), "GPP": float(gpp[a:b].mean()), "NINPUT": float(nin[a:b].mean()), "NLOST": float(nlost[a:b].mean()), "DON": float(don[a:b].mean()), "DIN": float((nlost - don)[a:b].mean()),
             "ST": float(st[a:b].mean()), "LAB": float(lab[a:b].mean()), "ORG": float(orgu[a:b].mean()), "ORG_share_of_ST_LAB": float(orgu[a:b].mean() / (st[a:b].mean() + lab[a:b].mean())), "AVLN_side_uptake": float(st[a:b].mean() + lab[a:b].mean() - orgu[a:b].mean()),
             "CN_org": float(cnorg[a:b].mean()), "ALD": float(np.nanmean(ald[a:b]))}
        d = bg[(bg.yr >= a) & (bg.yr < b) & bg.type.isin([1, 2])]; n = b - a
        w["bageq_org"] = {c: float(d[c].sum() / n) for c in ("gross_eff", "immob_eff", "net_raw", "net_post")}
        for il in (1, 2, 3): dd = bg[(bg.yr >= a) & (bg.yr < b) & (bg.il == il)]; w[f"bageq_il{il}"] = {c: float(dd[c].sum() / n) for c in ("gross_eff", "immob_eff", "net_raw", "net_post")}
        if b - a >= 100 or k in ("y51-100",): w["closure"] = g.gate(V, a + 1, b)
        o[k] = w
    return o
out = {}
for s in sys.argv[2:]:
    out[s] = one(s)
json.dump(out, open(sys.argv[1], "w"), default=float)
C, P = out["N2_T_R133_C"], out["N2_T_R133_P"]
print("events", C["events"], P["events"])
for k in ("y1-10", "y51-100", "y91-100", "y191-200", "y201-300", "y291-300", "y1-300"):
    c, p = C[k], P[k]
    print(k, "| ugg C %.2f P %.2f (alt %.2f/%.2f) L1 %.2f/%.2f L2 %.2f/%.2f L3 %.2f/%.2f | NPP %.1f/%.1f GPP %.1f/%.1f DIN %.4f/%.4f DON %.4f/%.4f | ST %.3f/%.3f LAB %.3f/%.3f ORG %.3f/%.3f share %.3f/%.3f | CNorg %.1f/%.1f ALD %.3f/%.3f" % (c["ugg"], p["ugg"], c["ugg_alt"], p["ugg_alt"], c["L1"], p["L1"], c["L2"], p["L2"], c["L3"], p["L3"], c["NPP"], p["NPP"], c["GPP"], p["GPP"], c["DIN"], p["DIN"], c["DON"], p["DON"], c["ST"], p["ST"], c["LAB"], p["LAB"], c["ORG"], p["ORG"], c["ORG_share_of_ST_LAB"], p["ORG_share_of_ST_LAB"], c["CN_org"], p["CN_org"], c["ALD"], p["ALD"]))
for k in ("y1-100", "y101-200", "y201-300"):
    pass
for nm, o in (("C", C), ("P", P)):
    for k in ("y51-100", "y101-200", "y201-300", "y1-300"):
        if "closure" in o[k]: print(nm, k, "closure", o[k]["closure"]["closure"], "res max %.1e mean %.1e" % (o[k]["closure"]["residual_max_abs"], o[k]["closure"]["residual_mean"]))
