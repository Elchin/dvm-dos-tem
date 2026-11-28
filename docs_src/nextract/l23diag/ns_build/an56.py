#!/usr/bin/env python3
"""Section 56 L23DIAG (read-only, 0 core-h): what feeds the N-poor soil layers 2-3 (C:N 175-254) in the section 53/54 runs.
Existing outputs/restarts only + code rules (Soil_Bgc::prepareIntegration litter routing, Cohort::getSoilFineRootFrac_Monthly root
fractions, NOrgUptake.h). Litter by PFT/part is reconstructed from yearly NPP (litterfall ~ NPP at the near-steady state, vegetation
C drift < 0.3 g C/yr). -> dataN2/an56.json"""
import json, glob, os, hashlib, numpy as np, netCDF4 as nc
T = "/home/ejafarov/tem-dev/hg_t2/"; S2 = T + "sites2/"
src = open(T + "src/an55.py").read(); exec(src[:src.index("def model(key, dist):")])      # snapshot, potential, layer_net, constants (no writes)
O55 = json.load(open(T + "dataN2/an55.json")); PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; PART = ["leaf", "stem", "root"]
def rd(f, k): x = nc.Dataset(f); return np.asarray(x.variables[k][:], float)
def layers_of(f):
    x = nc.Dataset(f); g = lambda k: np.asarray(x.variables[k][:], float)[0, 0]; n = int(g("numsl"))
    C = {p: g(q)[:n] for p, q in zip(POOLS, ("rawc", "soma", "sompr", "somcr"))}
    return dict(n=n, dz=g("DZsoil")[:n], type=g("TYPEsoil")[:n].astype(int), C=C, orgn=g("orgn")[:n], avln=g("avln")[:n], rootfrac=g("rootfrac"), nonvasc=g("nonvascular")[:7].astype(int), q=g("prvltrfcnA")[:, :n])
def rootfrac_layers(L, ip):
    """replicates Cohort::assignSoilLayerRootFrac (10 root layers of 0.1 m, linear interpolation of the cumulative profile)"""
    cum = np.cumsum(L["rootfrac"][:, ip]); dz = L["dz"]; z = np.concatenate([[0.0], np.cumsum(dz)[:-1]]); moss = dz[L["type"] == 0].sum(); out = np.zeros(L["n"])
    def cumat(depth):
        if depth <= 0: return 0.0
        i = min(int(depth / 0.1), 9); lo = cum[i - 1] if i > 0 else 0.0
        return lo + (cum[i] - lo) * min((depth - 0.1 * i) / 0.1, 1.0) if depth < 1.0 else cum[9]
    for l in range(L["n"]):
        if L["type"][l] > 0: out[l] = max(0.0, cumat(z[l] + dz[l] - moss) - cumat(z[l] - moss))
    return out
def litter(key, L):
    d = S2 + "N2_T_RHF_" + key + "/output/"; npp = rd(d + "NPP_yearly_sp.nc", "NPP")[150:200, :, :, 0, 0].mean(0)   # (part, pft)
    vegc = rd(d + "VEGC_yearly_sp.nc", "VEGC")[:, :, :, 0, 0]; drift = [float(np.polyfit(np.arange(50), vegc[150:200, :, ip].sum(1), 1)[0]) for ip in range(7)]
    fr = np.array([rootfrac_layers(L, ip) for ip in range(7)])                                                              # (pft, layer)
    rootlit = npp[2, :7]; w = (fr * rootlit[:, None]).sum(0); w = w / w.sum()                                              # rtlfalfrac_l (Cohort.cpp 2506-2527)
    nv = L["nonvasc"]; first = [l for l in range(L["n"]) if L["type"][l] == 1][0]
    above_vasc = {PFT[ip]: float(npp[0, ip] + npp[1, ip]) for ip in range(7) if nv[ip] == 0}; moss = {PFT[ip]: float(npp[:, ip].sum()) for ip in range(7) if nv[ip] > 0}
    Cin = np.zeros(L["n"]); by = {l: {} for l in range(L["n"])}
    for l in range(L["n"]):
        if L["type"][l] > 0:
            for ip in range(7):
                r = rootlit[ip] * fr[ip, l] / (fr[:, :].T @ rootlit)[l] * w[l] * rootlit.sum() if (fr[:, :].T @ rootlit)[l] > 0 else 0.0
                if r > 0: by[l]["root " + PFT[ip]] = float(r)
            Cin[l] = w[l] * rootlit.sum()
    for k, v in above_vasc.items(): by[first]["above " + k] = v
    for k, v in moss.items(): by[first]["moss death " + k] = v
    Cin[first] += sum(above_vasc.values()) + sum(moss.values())
    ltr = L["q"].sum(0) / L["q"].shape[0]
    return dict(first_litter_layer=first, rtlfalfrac=w.tolist(), rootfrac_layer=fr.tolist(), Cin=Cin.tolist(), by_source=by, ltr_cn=ltr.tolist(), npp_part=npp[:, :7].tolist(), veg_drift=drift,
                root_litter_total=float(rootlit.sum()), above_vasc_total=float(sum(above_vasc.values())), moss_death_total=float(sum(moss.values())))
O = {}
eq = layers_of(S2 + "N2_T_RHF_A/restart_in/restart-eq.nc")
for key in ("A", "B"):
    L = layers_of(S2 + "N2_T_RHF_" + key + "/output/restart-sp.nc"); lit = litter(key, L); n = L["n"]; Cl = sum(L["C"][p] for p in POOLS)
    Nin = np.where(np.array(lit["ltr_cn"]) > 0, np.array(lit["Cin"]) / np.maximum(np.array(lit["ltr_cn"]), 1e-9), 0.0)
    rows = []
    for l in range(1, 6):
        rows.append(dict(layer=l, type=int(L["type"][l]), dz_end=float(L["dz"][l]), C_end=float(Cl[l]), N_end=float(L["orgn"][l]), CN_end=float(Cl[l] / L["orgn"][l]),
                         pools_C={p: float(L["C"][p][l]) for p in POOLS}, slow_share=float((L["C"]["sompr"][l] + L["C"]["somcr"][l]) / Cl[l]),
                         avln_end=float(L["avln"][l]), Cin=lit["Cin"][l], Nin=float(Nin[l]), ltr_cn=lit["ltr_cn"][l], C_resid_yr=float(Cl[l] / lit["Cin"][l]) if lit["Cin"][l] > 0 else None,
                         N_turn_yr=float(L["orgn"][l] / Nin[l]) if Nin[l] > 0 else None, rtlfalfrac=lit["rtlfalfrac"][l], by_source=lit["by_source"][l]))
    eqC = sum(eq["C"][p] for p in POOLS); eqrows = [dict(layer=l, type=int(eq["type"][l]), dz=float(eq["dz"][l]), C=float(eqC[l]), N=float(eq["orgn"][l]), CN=float(eqC[l] / eq["orgn"][l]) if eq["orgn"][l] > 0 else None) for l in range(1, 6)]
    O[key] = dict(rows=rows, eq_rows=eqrows, lit=lit, Cstock_top5_end=float(Cl[1:6].sum()), Cstock_top5_eq=float(eqC[1:6].sum()), N_top5_end=float(L["orgn"][1:6].sum()), N_top5_eq=float(eq["orgn"][1:6].sum()))
    # LON (organic-N pool available to NORG) per layer at the end state and its share of ORGN
    lon = [norg_lon for norg_lon in [float(L["orgn"][l] * min(1.0, (L["C"]["raw"][l] + L["C"]["soma"][l]) / Cl[l])) if Cl[l] > 0 else 0.0 for l in range(n)]]
    O[key]["LON"] = lon[:6]; O[key]["LON_share_of_total_top5"] = [v / sum(lon[1:6]) for v in lon[1:6]]
    # counterfactual (first-order, fixed states): thin layers 2-3 at C:N 60 -> net min of the layered model (calibrated imm and thawed set from an55.json)
    S = snapshot("N2_T_RHF_" + key); pot = potential(S); a = S["a"].copy(); cf = {}
    for dist in ("uni", "avln"):
        M = O55[key][dist]; u = np.where(S["ok"], 1.0, 0.0) if dist == "uni" else np.where(S["ok"], S["avln"] / S["dz"], 0.0)
        if dist == "avln": u = u / u.max()
        for cn_t in (40.0, 50.0, 60.0, 80.0, 100.0, 150.0):
            a2 = a.copy(); a2[2] = a2[3] = 1.0 / cn_t; net = 0.0; netb = 0.0
            for m in THAW:
                k = M["thaw_layers_k"][m]; mk = (np.arange(S["n"]) < k) & S["ok"]; pm = {p: pot[p] * mk for p in POOLS}; imm = np.minimum(M["c"][m] * u * mk, 0.999)
                net += layer_net(M["E"][m], pm, a2, imm, KAP, TCN)[2].sum(); netb += layer_net(M["E"][m], pm, a, imm, KAP, TCN)[2].sum()
            cf[f"{dist}_cn{int(cn_t)}"] = dict(net_thaw_base=float(netb), net_thaw_cf=float(net), added_N_g=float(sum(S["C"][p][2] + S["C"][p][3] for p in POOLS) / cn_t - S["orgn"][2] - S["orgn"][3]))
    O[key]["counterfactual_layers23"] = cf
# earlier runs (end-of-sp restart states of the N2_T_* family)
runs = []
for d in sorted(glob.glob(S2 + "N2_T_*"), key=os.path.getmtime):
    f = d + "/output/restart-sp.nc"
    if not os.path.exists(f): continue
    try:
        x = nc.Dataset(f); g = lambda k: np.asarray(x.variables[k][:], float)[0, 0]; n = int(g("numsl"))
        if n < 0: continue
        c = (g("rawc") + g("soma") + g("sompr") + g("somcr"))[:5]; o = g("orgn")[:5]
        cfg = json.load(open(d + "/config.js"))["model_settings"] if os.path.exists(d + "/config.js") else {}
        yrs = None
        for fy in glob.glob(d + "/output/*_yearly_sp.nc"):
            yrs = int(nc.Dataset(fy).variables[os.path.basename(fy).split("_")[0]].shape[0]); break
        if yrs is None:
            for fm in glob.glob(d + "/output/*_monthly_sp.nc"):
                yrs = int(nc.Dataset(fm).variables[os.path.basename(fm).split("_")[0]].shape[0] // 12); break
        runs.append(dict(run=os.path.basename(d), years=yrs, norg=cfg.get("n_org_uptake") or 0, cap=cfg.get("n_uptake_shared_cap"), vrn=cfg.get("veg_rm_n_release") or 0, tfd=cfg.get("thawfrac_decomp") or 0,
                         CN=[float(c[l] / o[l]) if o[l] > 0 else None for l in (1, 2, 3, 4)], N=[float(o[l]) for l in (1, 2, 3, 4)]))
    except Exception as e: pass
O["runs"] = runs
md5 = {os.path.basename(d): hashlib.md5(open(d + "/restart_in/restart-eq.nc", "rb").read()).hexdigest()[:10] for d in sorted(glob.glob(S2 + "N2_T_*")) if os.path.exists(d + "/restart_in/restart-eq.nc")}
O["restart_in_md5"] = md5; O["eq_rows_ref"] = O["A"]["eq_rows"]
json.dump(O, open(T + "dataN2/an56.json", "w"), indent=1)
for key in ("A", "B"):
    R = O[key]; print("=====", key, "litter totals root %.2f above-vasc %.2f moss-death %.2f g C/yr" % (R["lit"]["root_litter_total"], R["lit"]["above_vasc_total"], R["lit"]["moss_death_total"]), "first litter layer", R["lit"]["first_litter_layer"])
    print(" eq rows", [(r["layer"], r["type"], round(r["dz"], 3), round(r["C"]), round(r["N"], 1), None if r["CN"] is None else round(r["CN"])) for r in R["eq_rows"]])
    for r in R["rows"]:
        print(" L%d type %d dz %.3f C %.0f N %.2f C:N %.0f slow %.2f | Cin %.2f Nin %.3f ltrCN %.0f rtfrac %.3f | C resid %.0f yr N turn %.0f yr | LON share %.2f" % (r["layer"], r["type"], r["dz_end"], r["C_end"], r["N_end"], r["CN_end"], r["slow_share"], r["Cin"], r["Nin"], r["ltr_cn"], r["rtlfalfrac"], r["C_resid_yr"] or -1, r["N_turn_yr"] or -1, R["LON_share_of_total_top5"][r["layer"] - 1]))
        print("    by source", {k: round(v, 2) for k, v in r["by_source"].items()})
    print(" counterfactual", {k: {a: round(b, 3) for a, b in v.items()} for k, v in R["counterfactual_layers23"].items()})
print("runs", len(runs)); 
for r in runs: print(r["run"], r["years"], "norg", r["norg"], "cap", r["cap"], "vrn", r["vrn"], "tfd", r["tfd"], "CN L1-4", [None if c is None else round(c) for c in r["CN"]])
print("restart_in md5 groups", {v: [k for k, w in md5.items() if w == v][:3] + ["..."] for v in set(md5.values())})
