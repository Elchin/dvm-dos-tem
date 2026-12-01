"""Section 64 GRIDPLAN: offline planning arithmetic only (0 core-h, no model run).  Reads dataN2/an63.json (F1/F0 sp200 + eq budgets) -> dataN2/an64.json
fnloss coupling: AVLN balance NIN + NET - Uinorg = NLOST = k*AVLN, k = c*fnloss (leach monthly = dzAVLN/totdzliq*fnloss*qdrain, Soil_Bgc.cpp ~2446, linear while the monthly cap is not hit).
Uptake model for arms: per-PFT total uptake is demand set (NPP/c2neven); NORG split proportional to demands (splitUptake): org share s' = L*r/(L*r+1), r = s/(1-s), L = a_p scale;
moss/lichen demand scales with 1/C:N (factor m). All numbers FIRST-ORDER, no feedback of AVLN/NPP; flagged as such."""
import json, os, numpy as np
T = os.path.expanduser("~/tem-dev/hg_t2/"); R = json.load(open(T + "dataN2/an63.json")); out = {}
PF = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]
# ---- c: leach rate per unit fnloss (yr-1), from the four F1/F0 sp/eq budgets
cs = {f"{a}_{s}": R[a][s]["fractions"]["leach_rate_per_yr"] / R["cfg"]["fnloss_CMT06"] for a in ("F1", "F0") for s in ("sp", "eq")}
c0 = float(np.mean(list(cs.values()))); out["c_cases"] = cs; out["c_central"] = c0; clo, chi = min(cs.values()) - 3, max(cs.values()) + 3  # +-3 for seasonal-shape change
out["c_range"] = [clo, chi]; AT, AL, AH = 0.48, 0.48 * 0.7, 0.48 * 1.3
tab = {}
for nin in (0.10, 0.15, 0.25):
    tab[str(nin)] = dict(fnloss=nin / (c0 * AT), fnloss_lo=nin / (chi * AH), fnloss_hi=nin / (clo * AL), AVLN_at_fnloss_0p01=nin / (c0 * 0.01))
out["fnloss_closed"] = tab
# ---- first-order uptake split for the six arms
u = R["F1"]["sp"]["uptake"]; T_p = np.array(u["pft_total"]); s_p = np.array(u["org_share_pft"]); NETF1 = R["F1"]["sp"]["netmin"]["net_annual"]; tg = np.array(R["cfg"]["calib_targets_nup_pft"])
def arm(m, L):
    org = np.zeros(7); inorg = T_p.copy()
    for p in range(4):
        r = s_p[p] / (1 - s_p[p]); sh = L * r / (L * r + 1); org[p] = T_p[p] * sh; inorg[p] = T_p[p] * (1 - sh)
    for p in (4, 5, 6): inorg[p] = T_p[p] * m; org[p] = 0
    tot = org + inorg
    return dict(inorg_pft=inorg.tolist(), org_pft=org.tolist(), Uinorg=float(inorg.sum()), Uorg=float(org.sum()), Utot=float(tot.sum()), org_share=float(org.sum() / tot.sum()),
                vasc_total=float(tot[:4].sum()), moss_ratio_to_target=(tot[4:] / tg[4:]).tolist(), moss_inorg=float(inorg[4:].sum()), vasc_inorg=float(inorg[:4].sum()))
arms = {}
for m in (1.0, 0.3):
    for L in (1.0, 0.6, 0.35):
        a = arm(m, L); a["dORGN_dt_if_NET_0p20"] = a["Uinorg"] - NETF1
        for nin in (0.10, 0.15, 0.25):
            nl = nin + NETF1 - a["Uinorg"]; a[f"NLOST_star_{nin}"] = nl
            a[f"fnloss_for_AVLN0p48_{nin}"] = max(nl, 0) / (c0 * AT)
            a[f"AVLN_star_at_closed_fnloss_{nin}"] = nl / (c0 * tab[str(nin)]["fnloss"])
        arms[f"m{m}_L{L}"] = a
out["arms"] = arms; out["NET_F1_eq_sp"] = NETF1
# ---- moss factor needed for each PFT to hit target
out["moss_m_for_target"] = (tg[4:] / T_p[4:]).tolist(); out["moss_cn_now"] = [47.39, 43.05, 66.09]; out["moss_cn_target_implied"] = [None, None, None]
# ---- ORGN relaxation: d(ORGN)/dt = Uinorg - NET, NET ~ proportional to ORGN
ORGN = R["F1"]["sp"]["stores"]["ORGN"]; mu = NETF1 / ORGN; out["orgn_tau_yr"] = 1 / mu; out["orgn_star_if_Uinorg_0p42"] = ORGN * 0.42 / NETF1
# ---- cost (core-s): build (pr100+eq1000), sp200
B = (125, 144, 200); S = (28, 32, 45)
def cost(nb, ns, i): return (nb * B[i] + ns * S[i]) / 3600.0
out["cost"] = dict(core=[cost(6, 6, i) for i in range(3)], follow=[cost(4, 4, i) for i in range(3)], both=[cost(10, 10, i) for i in range(3)], cap_core=0.42, cap_follow=0.28, cap_both=0.70)
json.dump(out, open(T + "dataN2/an64.json", "w"), indent=1)
P = lambda x, n=4: f"{x:.{n}f}"
print("c cases", {k: round(v, 1) for k, v in cs.items()}, "central", round(c0, 1), "range", round(clo, 1), round(chi, 1))
for k, v in tab.items(): print("NIN", k, "fnloss", P(v["fnloss"], 5), "range", P(v["fnloss_lo"], 5), P(v["fnloss_hi"], 5), "AVLN if fnloss stays 0.01:", P(v["AVLN_at_fnloss_0p01"], 3))
for k, a in arms.items(): print(k, "Uinorg", P(a["Uinorg"]), "vasc_in", P(a["vasc_inorg"]), "moss_in", P(a["moss_inorg"]), "orgshare", P(a["org_share"], 3), "vasc_tot", P(a["vasc_total"], 3), "moss x tgt", [round(x, 2) for x in a["moss_ratio_to_target"]], "dORGN", P(a["dORGN_dt_if_NET_0p20"], 3), "NLOST*(.15)", P(a["NLOST_star_0.15"], 3), "fnloss(.15)", P(a["fnloss_for_AVLN0p48_0.15"], 5), "AVLN*@closed", P(a["AVLN_star_at_closed_fnloss_0.15"], 3))
print("m for target", [round(x, 3) for x in out["moss_m_for_target"]], "ORGN tau yr", round(1 / mu), "ORGN* for NET .42", round(out["orgn_star_if_Uinorg_0p42"]))
print("cost core-h lo/c/hi: core", [round(x, 3) for x in out["cost"]["core"]], "follow", [round(x, 3) for x in out["cost"]["follow"]], "both", [round(x, 3) for x in out["cost"]["both"]])
# ---- NORG scale L at which equilibrium NET = Uinorg = 0.42 with moss/lichen at target (0.055): vascular inorganic must be 0.365
def vin(L): return sum(T_p[p] / (L * s_p[p] / (1 - s_p[p]) + 1) for p in range(4))
lo, hi = 0.01, 1.0
for _ in range(60):
    mid = (lo + hi) / 2
    if vin(mid) > 0.42 - tg[4:].sum(): lo = mid
    else: hi = mid
out["L_for_NET_0p42_closure"] = mid; json.dump(out, open(T + "dataN2/an64.json", "w"), indent=1); print("NORG scale for NET=Uinorg=0.42 with moss at target:", round(mid, 3))
