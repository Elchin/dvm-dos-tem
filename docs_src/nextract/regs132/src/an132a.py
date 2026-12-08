# §132a: organic AVLN (ug/g) for RI and REF, by layer; drift; BAGEQ process split; existing-arm context. Existing output only. Read only.
import re, sys, json, numpy as np, pandas as pd, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
L = (S / "N2_T_R89_C_K/params/cmt_envground.txt").read_text().splitlines(); cur = None; BD = {}
for l in L:
    m = re.match(r"//\s*CMT(\d+)", l)
    if m: cur = int(m.group(1))
    if cur == 6 and "bulkden" in l: BD[re.search(r"bulkden\((\w)\)", l).group(1)] = float(l.split()[0])
tm = {0: "m", 1: "f", 2: "h"}
def rd(s, v):
    a = nc.Dataset(S / s / "output" / f"{v}_yearly_eq.nc")[v][:]; a = np.ma.filled(a.astype(float), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, float); a[np.abs(a) > 1e20] = np.nan; return a[..., 0, 0]
def cat(ss, v): return np.concatenate([rd(s, v) for s in ss], axis=0)
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"]}
WIN = {"y1-10": (0, 10), "y91-100": (90, 100), "y191-200": (190, 200), "y291-300": (290, 300), "y201-300": (200, 300)}
out = {"BD_g_m3": BD}
def ugg_series(A, Z, T, C):
    ny = A.shape[0]; ser = []; alt = []; lay = []
    for y in range(ny):
        org = [i for i in range(1, A.shape[1]) if np.isfinite(Z[y, i]) and Z[y, i] > 0 and round(T[y, i]) in (1, 2)]
        mass = [Z[y, i] * BD[tm[int(round(T[y, i]))]] for i in org]
        ser.append(sum(A[y, i] for i in org) / sum(mass) * 1e6); alt.append(sum(A[y, i] for i in org) / (sum(C[y, i] for i in org) / 0.5) * 1e6)
        lay.append([(A[y, i] / (Z[y, i] * BD[tm[int(round(T[y, i]))]]) * 1e6, A[y, i], Z[y, i] * BD[tm[int(round(T[y, i]))]], C[y, i], Z[y, i], int(round(T[y, i]))) for i in org[:3]])
    return np.array(ser), np.array(alt), lay
def bag(ss):
    fr = []; off = 0
    for s in ss:
        d = pd.read_csv(S / s / "output/bageq_layer.csv"); d = d[d.stage == "eq"].copy(); d["yr"] = d["yr"] + off; off = d["yr"].max() + 1; fr.append(d)
    return pd.concat(fr)
ser = {}
for arm, ss in CH.items():
    A = cat(ss, "AVLN"); Z = cat(ss, "LAYERDZ"); T = cat(ss, "LAYERTYPE"); C = sum(np.nan_to_num(cat(ss, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); ON = cat(ss, "ORGN")
    s, alt, lay = ugg_series(A, Z, T, C); ser[arm] = (s, alt); r = {"ny": len(s)}
    r["series_org_ugg"] = [round(float(x), 4) for x in s]; r["series_org_ugg_alt"] = [round(float(x), 4) for x in alt]
    r["L0_AVLN_g_m2"] = {k: float(np.nanmean(A[a:b, 0])) for k, (a, b) in WIN.items()}
    for k, (a, b) in WIN.items():
        w = {"org_mean_ugg": float(np.mean(s[a:b])), "org_mean_ugg_sd_interannual": float(np.std(s[a:b], ddof=1)), "org_mean_ugg_alt_C_over_0.5": float(np.mean(alt[a:b])), "AVLN_org_g_m2": float(np.mean([sum(x[1] for x in lay[y]) for y in range(a, b)])), "mass_org_g_m2": float(np.mean([sum(x[2] for x in lay[y]) for y in range(a, b)])), "C_org_g_m2": float(np.mean([sum(x[3] for x in lay[y]) for y in range(a, b)])), "ORGN_org_g_m2": float(np.nanmean(np.nansum(ON[a:b, 1:4], axis=1)))}
        w["CN_org"] = w["C_org_g_m2"] / w["ORGN_org_g_m2"]
        for j in range(3):
            w[f"L{j+1}"] = dict(ugg=float(np.mean([lay[y][j][0] for y in range(a, b)])), AVLN=float(np.mean([lay[y][j][1] for y in range(a, b)])), mass=float(np.mean([lay[y][j][2] for y in range(a, b)])), dz=float(np.mean([lay[y][j][4] for y in range(a, b)])), type=lay[a][j][5], CN=float(np.mean([lay[y][j][3] for y in range(a, b)]) / np.nanmean(ON[a:b, j + 1])))
        r[k] = w
    x = np.arange(len(s)); 
    for nm, sl in (("y1-300", slice(0, 300)), ("y101-300", slice(100, 300)), ("y201-300", slice(200, 300))):
        p = np.polyfit(x[sl], s[sl], 1); res = s[sl] - np.polyval(p, x[sl]); se = np.sqrt(np.sum(res ** 2) / (len(res) - 2) / np.sum((x[sl] - x[sl].mean()) ** 2))
        r["slope_" + nm + "_per100"] = [float(p[0] * 100), float(se * 100 * 1.96), float(p[0] * 100 / np.mean(s[sl]) * 100)]
    # BAGEQ
    b = bag(ss); org = b[b.type.isin([1, 2])]; r["bageq"] = {}
    for k, (a, bb) in WIN.items():
        d = b[(b.yr >= a) & (b.yr < bb)]; n = bb - a; o = {}
        for nm, sub in (("L0", d[d.il == 0]), ("org", d[d.type.isin([1, 2])]), ("min", d[d.type == 3])):
            o[nm] = {c: float(sub[c].sum() / n) for c in ("gross_eff", "immob_eff", "net_raw", "net_post", "rh")}
        # by layer
        for il in (1, 2, 3):
            sub = d[d.il == il]; o[f"il{il}"] = {c: float(sub[c].sum() / n) for c in ("gross_eff", "immob_eff", "net_raw", "net_post", "rh")}
        # months: share of org net_post by month
        sub = d[d.type.isin([1, 2])].groupby("m").net_post.sum() / n; o["org_net_post_by_month"] = [float(sub.get(m, 0.0)) for m in range(12)]
        r["bageq"][k] = o
    # uptake and budget
    sm = lambda v: np.nansum(cat(ss, v).reshape(len(s), -1), axis=1)
    r["uptake"] = {k: dict(ST=float(np.mean(sm("NUPTAKEST")[a:b])), LAB=float(np.mean(sm("NUPTAKELAB")[a:b])), ORG=float(np.mean(sm("NUPTAKEORG")[a:b])), DON=float(np.mean(sm("DONLOST")[a:b])), NINPUT=float(np.mean(sm("NINPUT")[a:b])), NLOST=float(np.mean(sm("NLOST")[a:b]))) for k, (a, b) in WIN.items()}
    out[arm] = r
    print("==", arm)
    for k in WIN:
        w = r[k]; q = r["bageq"][k]
        print(" %-9s org %.2f +- %.2f (alt %.2f) | L1 %.2f L2 %.2f L3 %.2f | AVLN %.4f g/m2 mass %.0f | CNorg %.1f | L0 %.3f | net_post org %.3f raw %.3f L0 %.3f min %.3f | gross %.3f immob %.3f" % (k, w["org_mean_ugg"], w["org_mean_ugg_sd_interannual"], w["org_mean_ugg_alt_C_over_0.5"], w["L1"]["ugg"], w["L2"]["ugg"], w["L3"]["ugg"], w["AVLN_org_g_m2"], w["mass_org_g_m2"], w["CN_org"], r["L0_AVLN_g_m2"][k], q["org"]["net_post"], q["org"]["net_raw"], q["L0"]["net_post"], q["min"]["net_post"], q["org"]["gross_eff"], q["org"]["immob_eff"]))
    print(" slopes (per100 yr, +-95%, %):", {k: [round(x, 3) for x in r[k]] for k in r if k.startswith("slope_")})
    print(" uptake y201-300:", {k: round(v, 3) for k, v in r["uptake"]["y201-300"].items()}, "| layer dz/mass y201-300:", [(round(r["y201-300"][f"L{j}"]["dz"], 3), round(r["y201-300"][f"L{j}"]["mass"])) for j in (1, 2, 3)])
    print(" org net_post by month y201-300:", [round(x, 4) for x in r["bageq"]["y201-300"]["org_net_post_by_month"]])
json.dump(out, open(sys.argv[1], "w"), default=float)
