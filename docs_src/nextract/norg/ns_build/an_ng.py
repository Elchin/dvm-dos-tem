#!/usr/bin/env python3
"""NORG (section 42) analysis, read-only on outputs. Toolik-prod sp200 (base NX_T_D, mode 3 N2_T_NS3, NORG arms
N2_T_NG_*), Hg Toolik (N2_<arm>_S sp200 + N2_<arm>_C tr75), T5 split agreement. N closure: yearly
d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) - (NINPUT [+BNF_VEG] - NLOST); the organic uptake is internal (ORGN -> veg) so it
needs no term; the NSTARVE debt is a negative vegetation pool (corrected residual subtracts d(total debt)).
usage: an_ng.py [hg arms ...]  -> dataN2/an_ng.json + printed tables."""
import json, re, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
PFT = ["Decid", "Sedges", "Grasses", "Forbs", "Lichens", "Feather", "Sphag"]
def rd(d, v, st, pft=False):
    p = d / f"output/{v}_yearly_{st}.nc"
    if not p.exists(): return None
    with nc.Dataset(p) as f:
        x = f.variables[v]; a = np.array(x[:], float); dims = x.dimensions
    a = np.moveaxis(a, [dims.index("y"), dims.index("x")], [-2, -1])[..., 0, 0]; a = np.where(np.abs(a) > 1e20, np.nan, a)
    if pft: return a if ("pft" in dims and a.ndim == 2) else None
    return np.nansum(a.reshape(a.shape[0], -1), 1) if a.ndim > 1 else a
def debt(log):
    D = {}
    for y, ip, d in re.findall(r"NSTARVE y=(\d+) ip=(\d+) ndebt=(\S+) borrow=", Path(log).read_text(errors="ignore")):
        D.setdefault(int(ip), []).append(float(d))
    return D
def norgl(log):
    D = {}
    for y, ip, o, bf, rp, up, nd in re.findall(r"NORG y=(\d+) ip=(\d+) norg=(\S+) bf=(\S+) repay=(\S+) uptake=(\S+) ndebt=(\S+)", Path(log).read_text(errors="ignore")):
        D.setdefault(int(ip), []).append([float(o), float(bf), float(rp), float(up), float(nd)])
    return {k: np.array(v) for k, v in D.items()}
def summ(log):
    t = Path(log).read_text(errors="ignore"); o = {}
    m = re.findall(r"soil_safetynet_events=(\d+) veg_integrator_giveups=(\d+)", t)
    o["soil_giveups"], o["veg_giveups"] = (int(m[-1][0]), int(m[-1][1])) if m else (None, None)
    m = re.findall(r"NSTARVE summary: .*veg_giveups_pft=(\S+) ndebt_pft=(\S+) flagged_pft=(\S+) flags_total=(\d+)", t)
    if m: g = m[-1]; o["veg_giveups_pft"] = [int(x) for x in g[0].split(",")][:7]; o["ndebt_end_pft"] = [round(float(x), 5) for x in g[1].split(",")][:7]; o["flagged_pft"] = [int(x) for x in g[2].split(",")][:7]; o["flags_total"] = int(g[3])
    m = re.findall(r"NORG summary: .*norg_pft=(\S+) backfill_tot=(\S+) repay_tot=(\S+) orgcut_tot=(\S+) soil_guard=(\d+)", t)
    if m: g = m[-1]; o["norg_cum_pft"] = [round(float(x), 4) for x in g[0].split(",")][:7]; o["backfill_tot"] = float(g[1]); o["repay_tot"] = float(g[2]); o["orgcut_tot"] = float(g[3]); o["soil_guard"] = int(g[4])
    o["warnings"] = re.findall(r"NSTARVE WARNING: (PFT \d+ .*?year \d+)", t)
    o["exit"] = re.findall(r"EXIT=(\d+)", t)[-1:] 
    return o
def stats(d, st, nlast=50, sumd=None):
    o = {}; g = lambda v: rd(d, v, st)
    for v in ("NPP", "GPP", "NETNMIN", "AVLN", "ORGN", "VEGNTOT", "VEGC", "LAI", "NINPUT", "NLOST", "NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "SHLWC", "DEEPC", "MINEC"):
        a = g(v)
        if a is not None: o[v] = float(np.nanmean(a[-nlast:])); o[v + "_end"] = float(a[-1])
    if "NUPTAKEST" in o: o["uptake"] = o["NUPTAKEST"] + o.get("NUPTAKELAB", 0.0)
    st_ = sum((g(v) if g(v) is not None else 0) for v in ("VEGNTOT", "ORGN", "AVLN", "DEADN", "DWDN"))
    inp = g("NINPUT") - g("NLOST") + (g("BNF_VEG") if g("BNF_VEG") is not None else 0)
    res = np.diff(st_) - np.asarray(inp)[1:]
    o["Nres_series"] = res.tolist(); o["Nres_mean"] = float(res.mean()); o["Nres_max"] = float(np.abs(res).max())
    up = {}
    for v in ("NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "LAI"):
        a = rd(d, v, st, pft=True)
        if a is not None: up[v] = np.nanmean(a[-nlast:], 0)[:7].tolist()
    if "NUPTAKEST" in up: o["uptake_pft"] = [up["NUPTAKEST"][i] + up.get("NUPTAKELAB", [0] * 7)[i] for i in range(7)]
    if "NUPTAKEORG" in up: o["norg_pft"] = up["NUPTAKEORG"]
    if "LAI" in up: o["LAI_pft"] = up["LAI"]
    return o
def full(d, st, prev_debt=None):
    o = stats(d, st); o.update(summ(d / "run.log")); D = debt(d / "run.log"); o["debt"] = {ip: v for ip, v in D.items()}
    if D:
        n = min(len(v) for v in D.values()); tot = np.array([sum(D[ip][k] for ip in D) for k in range(n)])
        if prev_debt is not None: tot = np.concatenate([[prev_debt], tot])
        s = np.array(o["Nres_series"]); m = min(len(s), len(tot) - 1); c = s[-m:] - np.diff(tot)[-m:]
        o["Nres_corr_mean"] = float(c.mean()); o["Nres_corr_max"] = float(np.abs(c).max()); o["Nres_corr_series"] = c.tolist()
        o["debt_slope_last50"] = {ip: float(np.polyfit(np.arange(50), np.array(v[-50:]), 1)[0]) if len(v) >= 50 else None for ip, v in D.items()}
        o["debt_end_total"] = float(tot[-1])
    G = norgl(d / "run.log")
    if G:
        o["norg_yr"] = {ip: v.tolist() for ip, v in G.items()}
        k = 50; num = den = 0.0
        for ip in (1, 2):
            if ip in G: v = G[ip][-k:]; num += (v[:, 0] - v[:, 2]).sum(); den += v[:, 3].sum()
        o["org_share_gram"] = num / den if den > 0 else None
        o["org_share_pft"] = {ip: (float((v[-k:, 0] - v[-k:, 2]).sum() / v[-k:, 3].sum()) if v[-k:, 3].sum() > 0 else None) for ip, v in G.items()}
        o["repay_last50_pft"] = {ip: float(v[-k:, 2].mean()) for ip, v in G.items()}
        o["bf_last50_pft"] = {ip: float(v[-k:, 1].mean()) for ip, v in G.items()}
    return o
R = {"tlk": {}, "hg": {}, "t5": {}}
TL = [("base", "NX_T_D"), ("NS3", "N2_T_NS3")] + [(a, "N2_T_" + a) for a in ("NG_R", "NG_A5", "NG_K3", "NG_A5K3", "NG_RP0", "NG_P05", "NG_K3P2")]
for arm, dn in TL:
    d = S2 / dn
    if (d / "output").exists() and list((d / "output").glob("NPP_yearly_sp.nc")): R["tlk"][arm] = full(d, "sp")
for arm in ["off2", "v3", "ns3"] + sys.argv[1:]:
    dS, dC = S2 / f"N2_{arm}_S", S2 / f"N2_{arm}_C"
    if not dS.exists(): continue
    x = {"S": full(dS, "sp")}
    if (dC / "output").exists() and list((dC / "output").glob("NPP_yearly_tr.nc")):
        D = debt(dS / "run.log"); pd = sum(v[-1] for v in D.values()) if D else None
        x["C"] = full(dC, "tr", prev_debt=pd)
    R["hg"][arm] = x
def cmp(dA, stA, offA, dB, stB, n):
    out = {}
    for v in ("NPP", "GPP", "ORGN", "AVLN", "VEGNTOT", "VEGC", "NETNMIN", "NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "LAI"):
        a, b = rd(dA, v, stA), rd(dB, v, stB)
        if a is None or b is None: continue
        a = a[offA:offA + n]; b = b[:n]
        out[v] = dict(max_abs=float(np.nanmax(np.abs(a - b))), max_rel=float(np.nanmax(np.abs(a - b) / np.maximum(1e-12, np.abs(a)))), identical=bool(np.array_equal(a, b)))
    return out
for c, s in (("NORG_R", ("N2_T_NG_R", "N2_T_NG_R80")), ("mode3", ("N2_T_NG_S200", "N2_T_NG_S80"))):
    A, B = S2 / s[0], S2 / s[1]
    if (B / "output/NPP_yearly_sp.nc").exists(): R["t5"][c] = cmp(A, "sp", 120, B, "sp", 80)
if (S2 / "N2_T_NG_R80/run.log").exists(): R["t5"]["R80_debt"] = summ(S2 / "N2_T_NG_R80/run.log").get("ndebt_end_pft"); R["t5"]["R_debt"] = summ(S2 / "N2_T_NG_R/run.log").get("ndebt_end_pft")
(T / "dataN2/an_ng.json").write_text(json.dumps(R, indent=1, default=float))
f = lambda v: "-" if v is None else (f"{v:.4g}" if isinstance(v, float) else str(v))
K = ["NPP", "GPP", "uptake", "NUPTAKEORG", "NETNMIN", "AVLN", "ORGN_end", "VEGNTOT_end", "LAI", "soil_giveups", "veg_giveups", "org_share_gram", "Nres_mean", "Nres_max", "Nres_corr_mean", "Nres_corr_max", "debt_end_total"]
for arm, s in R["tlk"].items():
    print("tlk", arm, *(f"{k}={f(s.get(k))}" for k in K))
    print("    vgpft", s.get("veg_giveups_pft"), "debt_end", s.get("ndebt_end_pft"), "flag", s.get("flagged_pft"), "slope50", {k: (round(v, 5) if v is not None else None) for k, v in (s.get("debt_slope_last50") or {}).items()})
    print("    uptake_pft", [round(v, 4) for v in s.get("uptake_pft", [])], "norg_pft", [round(v, 4) for v in s.get("norg_pft", [])], "share_pft", {k: (round(v, 3) if v is not None else None) for k, v in (s.get("org_share_pft") or {}).items()}, "repay50", {k: round(v, 5) for k, v in (s.get("repay_last50_pft") or {}).items()}, "guard", s.get("soil_guard"))
for arm, x in R["hg"].items():
    for st in ("S", "C"):
        if st in x: s = x[st]; print("hg", arm, st, *(f"{k}={f(s.get(k))}" for k in K)); print("    vgpft", s.get("veg_giveups_pft"), "debt_end", s.get("ndebt_end_pft"), "flag", s.get("flagged_pft"), "uptake_pft", [round(v, 4) for v in s.get("uptake_pft", [])], "norg_pft", [round(v, 4) for v in s.get("norg_pft", [])], "share_pft", {k: (round(v, 3) if v is not None else None) for k, v in (s.get("org_share_pft") or {}).items()})
for c, v in R["t5"].items(): print("t5", c, json.dumps(v))
