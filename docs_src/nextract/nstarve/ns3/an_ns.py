#!/usr/bin/env python3
"""NSTARVE (section 40) analysis, read-only on outputs. Mode 3 (NS3) vs base and v3 (mode 2 + floor fix):
Toolik-prod sp200 (NX_T_D / N2_T_V3 / N2_T_NS3), Hg Toolik tr1946-75 (N2_off2 / N2_v3 / N2_ns3), HPC/TVC 4 nfeed
(e0_neutral_base_prod/A / N3_V3 / NS_NS3). N closure: yearly d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) - (NINPUT [+BNF_VEG] - NLOST);
for mode 3 the N debt is a negative vegetation pool, so the corrected residual subtracts d(total debt) (yearly NSTARVE lines).
Writes dataN2/an_ns.json."""
import json, re, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
H = Path.home() / "tem-dev"; T = H / "hg_t2"
src = (T / "src/nextract3/an_ne4.py").read_text(); exec(src[: src.index(chr(10) + "R = {" + chr(34) + "prod")])
def debt(log):
    D = {}
    for y, ip, d, b, r, g, f in re.findall(r"NSTARVE y=(\d+) ip=(\d+) ndebt=(\S+) borrow=(\S+) repay=(\S+) grow_years=(\d+) flagged=(\d+)", Path(log).read_text(errors="ignore")):
        D.setdefault(int(ip), []).append((int(y), float(d), float(b), float(r), int(g), int(f)))
    return D
def dtot(D):
    if not D: return None
    n = min(len(v) for v in D.values()); return np.array([sum(D[ip][k][1] for ip in D) for k in range(n)])
def corr(cl, D):
    s = np.array(cl.get("N_resid_series", [])); t = dtot(D)
    if t is None or len(s) == 0: return cl
    n = min(len(s), len(t) - 1); c = s[-n:] - np.diff(t)[-n:]
    return dict(cl, N_resid_mean_corr=float(c.mean()), N_resid_max_abs_corr=float(np.abs(c).max()), N_resid_series_corr=[float(v) for v in c])
def summ(log):
    t = Path(log).read_text(errors="ignore"); o = {}
    m = re.search(r"soil_safetynet_events=(\d+) veg_integrator_giveups=(\d+)", t); o["soil_giveups"], o["veg_giveups"] = (int(m.group(1)), int(m.group(2))) if m else (None, None)
    m = re.search(r"NSTARVE summary: .*veg_giveups_pft=(\S+) ndebt_pft=(\S+) flagged_pft=(\S+)", t)
    if m: o["veg_giveups_pft"] = [int(x) for x in m.group(1).split(",")][:7]; o["ndebt_end_pft"] = [float(x) for x in m.group(2).split(",")][:7]; o["flagged_pft"] = [int(x) for x in m.group(3).split(",")][:7]
    o["warnings"] = re.findall(r"NSTARVE WARNING: (PFT \d+ .*?year \d+)", t)
    return o
def laiy(o, st):
    p = list(Path(o).glob(f"LAI_yearly_{st}.nc"))
    if not p: return None
    v = nc.Dataset(p[0])["LAI"]; a = np.array(v[:], float); dims = v.dimensions
    a = np.moveaxis(a, [dims.index("y"), dims.index("x")], [-2, -1])[..., 0, 0]; a = np.where(np.abs(a) > 1e20, np.nan, a)
    return a
R = {"tlk": {}, "hg": {}, "prod": {}}
for arm, d in (("base", T / "sites2/NX_T_D"), ("V3", T / "sites2/N2_T_V3"), ("NS3", T / "sites2/N2_T_NS3")):
    x = run_dir(d, "tlk/" + arm, "tlk"); s = x["sp"]; s["closure"] = nclos(d / "output", "sp"); D = debt(d / "run.log")
    s["closure"] = corr(s["closure"], D); s.update(summ(d / "run.log")); s["debt"] = {ip: [v[1] for v in D[ip]] for ip in D}
    a = laiy(d / "output", "sp")
    if a is not None: s["LAI_pft_last50"] = (np.nanmean(a[-50:], 0)[:7].tolist() if a.ndim > 1 else [float(np.nanmean(a[-50:]))]); s["LAI_tot_last50"] = float(np.nansum(np.nanmean(a[-50:], 0))) if a.ndim > 1 else float(np.nanmean(a[-50:]))
    R["tlk"][arm] = x
def hgclos(dC):
    g = lambda v: (lambda a: a if a is not None else 0.0)(yv(dC, v, "tr"))
    st = sum(g(v) for v in ("VEGNTOT", "ORGN", "AVLN", "DEADN", "DWDN")); inp = g("NINPUT") + g("BNF_VEG") - g("NLOST")
    res = np.diff(st) - np.asarray(inp)[1:]
    return dict(N_resid_mean=float(res.mean()), N_resid_max_abs=float(np.abs(res).max()), N_resid_series=[float(v) for v in res])
src2 = (T / "src/nextract2/an_ne2_hg.py").read_text(); exec(src2[: src2.index("def one(")])
for arm in ("off2", "v3", "ns3"):
    dS, dC = T / f"sites2/N2_{arm}_S", T / f"sites2/N2_{arm}_C"; x = {}
    x["closure_tr"] = hgclos(dC); D = debt(dC / "run.log"); x["closure_tr"] = corr(x["closure_tr"], D)
    x["S"] = summ(dS / "run.log"); x["C"] = summ(dC / "run.log"); x["debt_S"] = {ip: [v[1] for v in w] for ip, w in debt(dS / "run.log").items()}; x["debt_C"] = {ip: [v[1] for v in w] for ip, w in D.items()}
    aS, aC = laiy(dS / "output", "sp"), laiy(dC / "output", "tr"); x["LAI_pft_tr_last30"] = np.nanmean(aC[-30:], 0)[:7].tolist(); x["LAI_pft_series"] = np.concatenate([aS, aC])[:, :7].tolist()
    R["hg"][arm] = x
C = ["HPC_Warming_nfeed", "HPC_NoWarming_nfeed", "TVC_Warming_nfeed", "TVC_NoWarming_nfeed"]
for c in C:
    for arm, d in (("base", Path.home() / "tem-dev/regress/out/e0_neutral_base_prod/A" / c), ("V3", T / "out/N3_V3" / c), ("NS3", T / "out/NS_NS3" / c)):
        x = run_dir(d, f"{arm}/{c}")
        for st in ("spin", "main"):
            sd = d / ("spin000" if st == "spin" else "main"); x[st]["closure"] = corr(nclos(sd / "output", "sc"), debt(sd / "run.log")); x[st].update(leaf(sd / "output")); x[st].update(summ(sd / "run.log"))
        R["prod"].setdefault(c, {})[arm] = x
(T / "dataN2/an_ns.json").write_text(json.dumps(R, indent=1, default=float))
K = ["NPP", "GPP", "uptake_per_yr", "NETNMIN", "AVLN", "VEGNTOT_end", "SOC_end", "ORGN_end", "LEAFC_annmax", "VEGC_mean", "LAI_tot_last50", "events_per_yr", "soil_giveups", "veg_giveups", "safetynet_share_of_uptake"]
f = lambda v: "-" if v is None else (f"{v:.4g}" if isinstance(v, float) else str(v))
for arm, x in R["tlk"].items():
    s = x["sp"]; cl = s["closure"]; print("tlk", arm, *(f"{k}={f(s.get(k))}" for k in K), "Nres=%.2e/%.2e" % (cl["N_resid_mean"], cl["N_resid_max_abs"]), "corr=%s/%s" % (f(cl.get("N_resid_mean_corr")), f(cl.get("N_resid_max_abs_corr"))), "vgpft=", s.get("veg_giveups_pft"), "debt_end=", s.get("ndebt_end_pft"), "flag=", s.get("flagged_pft"), "LAIpft=", [round(v, 3) for v in s.get("LAI_pft_last50", [])])
for arm, x in R["hg"].items():
    cl = x["closure_tr"]; print("hg", arm, "Nres_tr=%.2e/%.2e" % (cl["N_resid_mean"], cl["N_resid_max_abs"]), "corr=%s/%s" % (f(cl.get("N_resid_mean_corr")), f(cl.get("N_resid_max_abs_corr"))), "S", json.dumps({k: x["S"].get(k) for k in ("soil_giveups", "veg_giveups", "veg_giveups_pft", "ndebt_end_pft", "flagged_pft")}), "C", json.dumps({k: x["C"].get(k) for k in ("soil_giveups", "veg_giveups", "veg_giveups_pft", "ndebt_end_pft")}), "LAIpft", [round(v, 3) for v in x["LAI_pft_tr_last30"]])
for c in C:
    for arm, x in R["prod"][c].items():
        s = x["main"]; cl = s["closure"]; print("prod", c, arm, *(f"{k}={f(s.get(k))}" for k in K), "Nres=%.2e/%.2e" % (cl["N_resid_mean"], cl["N_resid_max_abs"]), "corr=%s/%s" % (f(cl.get("N_resid_mean_corr")), f(cl.get("N_resid_max_abs_corr"))))
