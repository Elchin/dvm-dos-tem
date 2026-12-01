#!/usr/bin/env python3
"""Section 66 PHIPLAN: offline planning arithmetic (0 core-h, no runs). Reads dataN2/an65.json (section 65 arms) and the section 65 sp outputs (read-only) -> dataN2/an66.json
(1) LON and phi_max caps in B5-B8 (+B1, F1): cap = phi*LON per layer (NOrgUptake.h lonLayer; Cohort.cpp 1612), (2) first-order phi_max -> organic/inorganic split -> AVLN balance -> net min,
(3) fnloss recheck, (4) soil C:N vs net min across the section 65 arms, (5) Sphagnum C:N consistency, (6) cost."""
import json, os, numpy as np, netCDF4 as nc
T = os.path.expanduser("~/tem-dev/hg_t2/"); S2 = T + "sites2/"; A = json.load(open(T + "dataN2/an65.json"))["arms"]; out = {}
def lay(site, v):
    with nc.Dataset(S2 + f"{site}/output/{v}_yearly_sp.nc") as f:
        x = f.variables[v]; x.set_auto_mask(False); a = np.array(x[:], float)
    a = a.reshape(a.shape[0], -1, a.shape[-2], a.shape[-1])[:, :, 0, 0]; return np.where((np.abs(a) > 1e20) | (a <= -9990.0), 0.0, a)
# ---- (1) LON and caps (sp years 150-199, all layers; thawed-layer gating not applied = upper bound)
SITES = {"F1": "N2_T_RBLD_S1", "B1": "N2_T_GRID_B1S", "B5": "N2_T_GRID_B5S", "B6": "N2_T_GRID_B6S", "B7": "N2_T_GRID_B7S", "B8": "N2_T_GRID_B8S"}; lon = {}
for k, s in SITES.items():
    O, R_, S_, P_, C_ = (lay(s, v)[150:200] for v in ("ORGN", "SOMRAWC", "SOMA", "SOMPR", "SOMCR")); f = np.maximum(R_, 0) + np.maximum(S_, 0); tot = f + np.maximum(P_, 0) + np.maximum(C_, 0)
    L = np.where((tot > 0) & (O > 0), O * np.minimum(f / np.where(tot > 0, tot, 1), 1.0), 0.0); org_up = (A[k]["pft_org"] and sum(A[k]["pft_org"]))
    lon[k] = dict(ORGN=float(O.sum(1).mean()), LON=float(L.sum(1).mean()), LON_over_ORGN=float(L.sum(1).mean() / O.sum(1).mean()), cap_month_phi0p2=float(0.2 * L.sum(1).mean()), org_uptake_yr=float(org_up), cap_over_uptake_month=float(0.2 * L.sum(1).mean() / (org_up / 12)),
                  LON_layers=L.mean(0)[:6].tolist())
out["LON"] = lon
# ---- (4) soil C:N vs net min across arms (eq last-100 layer-1 C:N, sp net min)
ks = ["F1", "B1", "B2", "B4", "B5", "B6", "B7", "B8"]; cn1 = np.array([A[k]["eq"]["layerCN_last100"][0] for k in ks]); nm = np.array([A[k]["net_min"] for k in ks]); av = np.array([A[k]["AVLN"] for k in ks])
b1 = np.polyfit(np.log(cn1), np.log(nm), 1); X = np.c_[np.ones(len(ks)), np.log(cn1), av]; co = np.linalg.lstsq(X, np.log(nm), rcond=None)[0]
out["cn_net"] = dict(arms=ks, cn_L1=cn1.tolist(), net=nm.tolist(), slope_logcn=float(b1[0]), fit2=dict(intercept=float(co[0]), b_logCN=float(co[1]), b_AVLN=float(co[2])), cn_for_net_0p42_at_slope=float(np.exp((np.log(0.42) - b1[1]) / b1[0])))
# ---- (2) phi_max -> first-order equilibrium (arm B5 state: moss ON, L 1.0; fnloss 0.0041 -> 0.0026)
b = A["B5"]; Tp = np.array(b["pft_total"]); Op = np.array(b["pft_org"]); sp_ = np.where(Tp[:4] > 0, Op[:4] / Tp[:4], 0); r0 = sp_ / (1 - sp_); M0 = float(Tp[4:].sum()); NIN = 0.15; A0 = b["AVLN"]; NET0 = b["net_min"]
c_b5 = b["NLOST"] / A0 / 0.0041; out["c_moss_on"] = {k: A[k]["NLOST"] / A[k]["AVLN"] / 0.0041 for k in ("B5", "B6", "B7", "B8")}; out["c_moss_off"] = {k: A[k]["NLOST"] / A[k]["AVLN"] / 0.0041 for k in ("B1", "B2", "B4")}
def solve(x, fn, c, gam, beta, vasc_only=True):
    k = c * fn; lo, hi = 1e-4, 3.0
    def resid(Av):
        r = r0 * (A0 / Av) ** gam; s = x * r / (x * r + 1); Uv = float((Tp[:4] * (1 - s)).sum()); NET = max(NET0 + beta * (Av - A0), 0.02)
        return NIN + NET - Uv - M0 - k * Av, Uv, NET
    if resid(lo)[0] < 0: Av = lo
    else:
        for _ in range(80):
            mid = (lo + hi) / 2
            if resid(mid)[0] > 0: lo = mid
            else: hi = mid
        Av = (lo + hi) / 2
    _, Uv, NET = resid(Av); U = Uv + M0; Utot = Tp.sum()
    return dict(AVLN=float(Av), Uinorg=float(U), NET=float(NET), dORGN_dt=float(U - NET), NLOST=float(k * Av), org_share=float(1 - U / Utot), vasc_org_share=float(1 - Uv / Tp[:4].sum()))
PHI = [0.20, 0.10, 0.05, 0.02, 0.01]; tab = {}
for ph in PHI:
    x = ph / 0.2; cen = solve(x, 0.0026, c_b5, 1.0, -0.3); runs = [solve(x, 0.0026, c, g, be) for c in (70.8, c_b5) for g in (0.5, 1.0) for be in (0.0, -0.3, -0.5)]
    cen["range"] = {k: [min(r[k] for r in runs), max(r[k] for r in runs)] for k in ("AVLN", "Uinorg", "NET", "dORGN_dt", "org_share")}; tab[str(ph)] = cen
out["phi_table"] = tab; out["inputs"] = dict(r0=r0.tolist(), s0=sp_.tolist(), M0=M0, A0=A0, NET0=NET0, c_B5=c_b5, NIN=NIN)
out["supply_bound_Uinorg_max"] = NIN + NET0 + (-0.3) * (0 - A0)   # AVLN -> 0, nothing leached
# ---- (3) fnloss recheck: fnloss that holds AVLN at 0.48 for each moss-on arm / a closed balance
fl = {}
for k in ("B5", "B6", "B7", "B8"):
    d = A[k]; c = d["NLOST"] / d["AVLN"] / 0.0041; fl[k] = dict(c=c, fnloss_hold_NLOST=0.0041 * d["AVLN"] / 0.48, fnloss_closed_NLOST_eq_NIN=0.15 / (c * 0.48), NIN_minus_NLOST=d["NINPUT"] - d["NLOST"], AVLN_at_0p0026=d["NLOST"] / (c * 0.0026))
out["fnloss"] = fl
# ---- (5) moss leaf C:N consistency (uptake = 0.865 * NPP / C:N at fixed NPP)
tg_up = {"Lichen": 0.010, "Feather": 0.033, "Sphag": 0.012}; tg_npp = {"Lichen": 2.19, "Feather": 8.0, "Sphag": 3.0}; cn_now = {"Lichen": 342.9, "Feather": 156.8, "Sphag": 66.09}; npp_b6 = dict(zip(("Lichen", "Feather", "Sphag"), A["B6"]["NPP_pft"][4:7]))
cn = {k: dict(cn_from_model_npp=0.865 * npp_b6[k] / tg_up[k], cn_from_target_npp=0.865 * tg_npp[k] / tg_up[k], model_npp_B6=npp_b6[k], target_npp=tg_npp[k], cn_used=cn_now[k]) for k in tg_up}
sup = A["B6"]["pft_total"][6]; inn_sph = 20.75; cn["Sphag_if_216"] = dict(supply_uptake_B6=sup, NPP_if_supply_limited=sup / 0.865 * 216, demand_uptake_at_216=0.865 * inn_sph / 216, cn_to_be_demand_limited_at_supply=0.865 * inn_sph / sup, cn_for_uptake_0p012_if_demand_limited=0.865 * inn_sph / 0.012)
out["moss_cn"] = cn
# ---- (7) cost (core-s): build 205/215/260, sp200 45/50/60, sp300 65/75/90
B = (205, 215, 260); S2_ = (45, 50, 60); S3 = (65, 75, 90); n = 5
cost = lambda nb, ns, bs, ss, i: (nb * bs[i] + ns * ss[i]) / 3600.0
out["cost"] = {"sp200": [cost(n, n, B, S2_, i) for i in range(3)], "sp300": [cost(n, n, B, S3, i) for i in range(3)], "rerun_sp200": [(B[i] + S2_[i]) / 3600 for i in range(3)], "rerun_sp300": [(B[i] + S3[i]) / 3600 for i in range(3)],
               "eq1500_sp300": [(n * (B[i] * 1.45 + S3[i])) / 3600 for i in range(3)], "branch_eq400_sp300": [(n * (B[i] * 0.45 + S3[i])) / 3600 for i in range(3)]}
json.dump(out, open(T + "dataN2/an66.json", "w"), indent=1, default=float)
P = lambda x, n=3: f"{x:.{n}f}"
print("LON:", {k: (P(v["ORGN"], 0), P(v["LON"], 1), P(v["LON_over_ORGN"]), "cap/month", P(v["cap_month_phi0p2"], 2), "org uptake yr", P(v["org_uptake_yr"], 2), "cap/uptake(month)", P(v["cap_over_uptake_month"], 1)) for k, v in lon.items()})
print("c moss on", {k: round(v, 1) for k, v in out["c_moss_on"].items()}, "off", {k: round(v, 1) for k, v in out["c_moss_off"].items()})
print("CN-net: slope dlnNet/dlnCN %.2f ; 2-var fit b_logCN %.2f b_AVLN %.2f ; CN for 0.42 %.0f" % (b1[0], co[1], co[2], out["cn_net"]["cn_for_net_0p42_at_slope"]))
print("r0 (org/inorg per PFT, B5):", np.round(r0, 1), "s0", np.round(sp_, 3), "M0", P(M0, 4), "supply bound Uinorg max", P(out["supply_bound_Uinorg_max"]))
for ph, v in tab.items(): print("phi", ph, "AVLN", P(v["AVLN"]), "Uinorg", P(v["Uinorg"]), "NET", P(v["NET"]), "dORGN/dt", P(v["dORGN_dt"]), "NLOST", P(v["NLOST"]), "org share", P(v["org_share"]), "| range NET", [P(x) for x in v["range"]["NET"]], "AVLN", [P(x) for x in v["range"]["AVLN"]], "Uinorg", [P(x) for x in v["range"]["Uinorg"]], "org", [P(x) for x in v["range"]["org_share"]])
print("fnloss", {k: {a: round(b, 4) for a, b in v.items()} for k, v in fl.items()})
print("moss CN", json.dumps({k: {a: round(b, 3) for a, b in v.items()} for k, v in cn.items()}))
print("cost core-h", {k: [round(x, 3) for x in v] for k, v in out["cost"].items()})
