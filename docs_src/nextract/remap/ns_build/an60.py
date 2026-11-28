#!/usr/bin/env python3
"""Section 60 analysis (REMAP): layer_n_remap_fix 0 (A) vs 1 (B) on the section 53 B config, 200 sp years, window 150-199, vs N2_T_RHF_A (= section 53 B). Derived from an58.py (MICB).
Original docstring: Section 58 analysis (MICB): micbnup x1 (layered baseline rerun) / x0.8 / x0.65 on the section 53 B config, years 0-174 of sp200 (all three runs hit the 35 s wall limit
at year ~175; no restart-sp.nc, no run-end summary), compared with N2_T_RHF_A (= section 53 B, full 200 yr) over the SAME years. Window years 124-173 (last 50 complete in all runs).
Read-only on outputs. -> dataN2/an58.json"""
import json, numpy as np, sys, os
exec(open(os.path.expanduser("~/tem-dev/hg_t2/src/rhf/an54.py")).read().split("def run(name):")[0])
YA, YB = 150, 200          # window [YA, YB) in sp years (0-based), complete in all runs
NAMES = {"base53B": "N2_T_RHF_A", "A": "N2_T_REMAP_A", "B": "N2_T_REMAP_B"}
slope = lambda s: float(np.polyfit(np.arange(YA, YB), np.asarray(s)[YA:YB], 1)[0])
def nlast(d):
    a = raw(d, "NPP")[0]; ok = [i for i in range(a.shape[0]) if np.isfinite(a[i]).any() and not np.all(np.isnan(a[i]))]; return ok[-1] + 1
def monthly(d, v):
    a = raw(d, v, "monthly")[0][:NY * 12]; return a
def run(name):
    d = S2 / name; yv = lambda v: raw(d, v)[0][:NY]; nl = nlast(d); assert nl >= YB, (name, nl)
    mm = {v: monthly(d, v) for v in ("NETNMIN", "NIMMOB", "RHSOM")}
    layered = mm["NETNMIN"].ndim == 2
    nm_l = mm["NETNMIN"] if layered else None
    nm = (np.nansum(mm["NETNMIN"], 1) if layered else mm["NETNMIN"]).reshape(NY, 12); imm = (np.nansum(mm["NIMMOB"], 1) if mm["NIMMOB"].ndim == 2 else mm["NIMMOB"]).reshape(NY, 12)
    rhm = mm["RHSOM"].reshape(NY, 12)
    W = lambda a: a[YA:YB]
    def aug(a):   # Aug(y)..Jul(y+1), starts y in [YA, YB-1)
        f = a.reshape(-1); return np.array([f[y * 12 + 7: y * 12 + 19].sum() for y in range(YA, YB - 1)])
    out = dict(name=name, years_complete=int(nl), layered=bool(layered), net_annual=float(W(nm).sum(1).mean()), net_aug_aug=float(aug(nm).mean()), net_thaw_May_Oct=float(W(nm)[:, 4:10].sum(1).mean()),
               net_winter_Nov_Apr=float(W(nm)[:, WIN].sum(1).mean()), nimmob_frac_annual=float(W(imm).sum(1).mean()), rh_som=float(W(rhm).sum(1).mean()), rh_winter=float(W(rhm)[:, WIN].sum(1).mean()))
    if layered:
        L = nm_l.reshape(NY, 12, -1); out["net_layer_annual"] = np.nanmean(W(L).sum(1), 0).tolist()
        org = np.nansum(L[:, :, :5], 2); out["net_organic_annual"] = float(W(org).sum(1).mean()); out["net_organic_aug_aug"] = float(aug(org).mean()); out["net_organic_thaw"] = float(W(org)[:, 4:10].sum(1).mean())
        out["net_deep_annual"] = float(W(np.nansum(L[:, :, 5:], 2)).sum(1).mean())
        out["layer_sum_vs_column_maxabs"] = None
        imL = mm["NIMMOB"].reshape(NY, 12, -1); out["nimmob_layer_annual"] = np.nanmean(W(imL).sum(1), 0).tolist()
    NPP = yv("NPP")[:, :, P7]; GPP = yv("GPP")[:, P7]; UST = yv("NUPTAKEST")[:, :, P7]; ULAB = yv("NUPTAKELAB")[:, P7]; UORG = yv("NUPTAKEORG")[:, P7]
    nppp = np.nanmean(W(NPP), 0).sum(0); up = np.nanmean(W(UST), 0).sum(0) + np.nanmean(W(ULAB), 0)
    out.update(NPP=float(nppp.sum()), NPP_pft=nppp.tolist(), GPP=float(np.nanmean(W(GPP), 0).sum()), uptake=float(up.sum()), uptake_pft=up.tolist(), uptake_org_pft=np.nanmean(W(UORG), 0).tolist(), uptake_org=float(np.nanmean(W(UORG), 0).sum()))
    NO = norgl(d / "run.log"); num = den = 0.0
    for ip in (1, 2):
        if ip in NO: v = np.asarray(NO[ip])[YA:YB]; num += (v[:, 0] - v[:, 2]).sum(); den += v[:, 3].sum()
    out["org_share_gram"] = float(num / den) if den > 0 else None
    cv = lambda v: col(raw(d, v)[0], NY)
    soil = {v: cv(v) for v in ("AVLN", "ORGN", "NINPUT", "NLOST", "SOMRAWC", "SOMA", "SOMPR", "SOMCR", "DEADC", "DWDC", "RHDWD", "DEEPC", "MINEC", "SHLWC")}
    SOC = soil["SOMRAWC"] + soil["SOMA"] + soil["SOMPR"] + soil["SOMCR"]; VC = yv("VEGC")[:, :, P7].sum((1, 2)); NPPT = NPP.sum((1, 2))
    cres = np.diff(VC + soil["DEADC"] + soil["DWDC"] + SOC) - (NPPT - rhm.sum(1) - soil["RHDWD"])[1:]
    g = lambda v: raw(d, v)[0][:NY]; st = g("VEGNTOT") + soil["ORGN"] + soil["AVLN"] + g("DEADN") + g("DWDN"); nres = np.diff(st) - (soil["NINPUT"] - soil["NLOST"])[1:]
    out.update(AVLN=float(np.nanmean(W(soil["AVLN"]))), ORGN=float(np.nanmean(W(soil["ORGN"]))), NINPUT=float(np.nanmean(W(soil["NINPUT"]))), NLOST=float(np.nanmean(W(soil["NLOST"]))), SOC=float(np.nanmean(W(SOC))),
               SOC_drift=slope(SOC), ORGN_drift=slope(soil["ORGN"]), AVLN_drift=slope(soil["AVLN"]), VEGC=float(np.nanmean(W(VC))), NPP_drift=slope(NPPT), net_drift=slope(nm.sum(1)),
               C_resid_max=float(np.nanmax(np.abs(cres[YA - 1:YB - 1]))), N_resid_max=float(np.nanmax(np.abs(nres[YA - 1:YB - 1]))), N_resid_all_max=float(np.nanmax(np.abs(nres[:nl - 1]))), C_resid_all_max=float(np.nanmax(np.abs(cres[:nl - 1]))),
               SOC_C_to_N=float(np.nanmean(W(SOC)) / np.nanmean(W(soil["ORGN"]))))
    out["series"] = dict(net=nm.sum(1)[:nl].tolist(), AVLN=soil["AVLN"][:nl].tolist(), NPP=NPPT[:nl].tolist(), SOC=SOC[:nl].tolist(), RH=rhm.sum(1)[:nl].tolist(), uptake=(UST.sum((1, 2)) + ULAB.sum(1))[:nl].tolist())
    X = cnn(d); out["cnn_diag"] = {k: float(np.nansum(np.nan_to_num(X[k][YA:YB]))) for k in X}
    return out
R = {k: run(v) for k, v in NAMES.items()}

R = {k: run(v) for k, v in NAMES.items()}
# ---- identity: arm A (layer_n_remap_fix 0) vs section 53 B (RHF_A) over all 200 years
dR, dA, dB = S2 / NAMES["base53B"], S2 / NAMES["A"], S2 / NAMES["B"]; idn = {}
for v in ("NPP", "VEGC", "GPP", "NLOST", "NINPUT", "NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "DEADC", "DWDC", "RHDWD", "SHLWC", "DEEPC", "MINEC", "VEGNSTR", "VEGNTOT", "INNPP", "RG", "RM", "NRESORB"):
    a, b = raw(dR, v)[0][:NY], raw(dA, v)[0][:NY]; idn[v] = bool(np.array_equal(a, b, equal_nan=True)) if a.shape == b.shape else None
for v in ("ORGN", "AVLN", "SOMRAWC", "SOMA", "SOMPR", "SOMCR"):      # reference is column, arm is layered: layer sum vs column
    a, b = raw(dR, v)[0][:NY], raw(dA, v)[0][:NY]; bs = np.nansum(b.reshape(NY, -1), 1); idn[v + "_layersum_vs_col_maxrel"] = float(np.nanmax(np.abs(a - bs) / (np.abs(a) + 1e-12)))
idn["RHSOM_monthly"] = bool(np.array_equal(monthly(dR, "RHSOM"), monthly(dA, "RHSOM"), equal_nan=True))
a = monthly(dR, "NETNMIN"); b = monthly(dA, "NETNMIN"); idn["NETNMIN_monthly_col_vs_layersum_maxabs"] = float(np.nanmax(np.abs(a - np.nansum(b, 1))))
a = monthly(dR, "NIMMOB"); b = monthly(dA, "NIMMOB"); idn["NIMMOB_monthly_bitwise"] = bool(np.array_equal(a, b, equal_nan=True))
xr, xa = nc.Dataset(dR / "output/restart-sp.nc"), nc.Dataset(dA / "output/restart-sp.nc"); bad = []; nv = 0
for k in xr.variables:
    if k in xa.variables:
        u, w = np.asarray(xr.variables[k][:]), np.asarray(xa.variables[k][:]); nv += 1
        if u.shape != w.shape or not np.array_equal(u, w, equal_nan=True) if u.dtype.kind == "f" else not np.array_equal(u, w): bad.append(k)
idn["restart_sp_vars_compared"] = nv; idn["restart_sp_vars_differing"] = bad
# first year arms diverge (NPP column/PFT, NETNMIN layer sum) and which variables differ
dv = {}
for v in ("NPP", "VEGC", "NUPTAKEST", "NLOST", "AVLN", "ORGN"):
    a, b = raw(dA, v)[0][:NY], raw(dB, v)[0][:NY]; a2, b2 = a.reshape(NY, -1), b.reshape(NY, -1); df = np.where(np.nanmax(np.abs(np.nan_to_num(a2) - np.nan_to_num(b2)), 1) > 0)[0]; dv[v] = int(df[0]) if len(df) else None
idn["first_diff_year_A_vs_B"] = dv
R["identity_A_vs_s53B"] = idn
R["window"] = [YA, YB - 1]
# ---- layer-resolved C, N, C:N (yearly layered SOM pools and ORGN), per layer idx 1-4 (idx 0 = moss); restart geometry
def lay(d, v): a = raw(d, v)[0][:NY]; return a.reshape(NY, -1)
def layers(name, key):
    d = S2 / name; C = sum(np.nan_to_num(lay(d, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); N = np.nan_to_num(lay(d, "ORGN")); AV = np.nan_to_num(lay(d, "AVLN"))
    cn = np.where(N > 0, C / np.maximum(N, 1e-12), np.nan); out = {}
    for i in range(0, 8):
        out[str(i)] = dict(C_series=C[:, i].tolist(), N_series=N[:, i].tolist(), AVLN_mean=float(np.nanmean(AV[YA:YB, i])), C_mean=float(np.nanmean(C[YA:YB, i])), N_mean=float(np.nanmean(N[YA:YB, i])),
                           CN_mean=float(np.nanmean(C[YA:YB, i]) / max(np.nanmean(N[YA:YB, i]), 1e-12)), CN_y0=float(cn[0, i]) if np.isfinite(cn[0, i]) else None, CN_end=float(cn[NY - 1, i]) if np.isfinite(cn[NY - 1, i]) else None)
    out["stack_fibric_C_end"] = float(C[NY - 1, 1:4].sum()); out["stack_fibric_N_end"] = float(N[NY - 1, 1:4].sum()); out["humic_C_end_L4"] = float(C[NY - 1, 4]); out["humic_N_end_L4"] = float(N[NY - 1, 4])
    out["total_orgn_end"] = float(N[NY - 1].sum()); out["total_C_end"] = float(C[NY - 1].sum()); out["avln_total_mean"] = float(np.nanmean(AV[YA:YB].sum(1)))
    return out
R["layers"] = {k: layers(v, k) for k, v in NAMES.items() if k != "base53B"}
nm = {k: monthly(S2 / v, "NETNMIN").reshape(NY, 12, -1) for k, v in NAMES.items() if k != "base53B"}
for k in nm:
    L_ = nm[k]; W_ = L_[YA:YB]
    R[k]["net_layer_thaw_May_Oct"] = np.nanmean(W_[:, 4:10].sum(1), 0).tolist(); R[k]["net_layer_annual_all"] = np.nanmean(W_.sum(1), 0).tolist()
    R[k]["net_layer_series_L1_4"] = [np.nansum(L_[:, :, i], 1).tolist() for i in (1, 2, 3, 4)]
    R[k]["net_layer_pos_months_L1_4"] = [float((W_[:, :, i] > 1e-12).mean()) for i in (1, 2, 3, 4)]
POOLS = ("rawc", "soma", "sompr", "somcr")
def snap(path):
    x = nc.Dataset(path); g = lambda k: np.asarray(x.variables[k][:], float)[0, 0]; n = int(g("numsl")); d = dict(n=n, type=g("TYPEsoil")[:n], dz=g("DZsoil")[:n], orgn=g("orgn")[:n], avln=g("avln")[:n])
    for p in POOLS: d[p] = g(p)[:n]
    d["C"] = sum(d[p] for p in POOLS); return d
Cf = lambda z: 0.0652 * (100 * z) ** 0.708 * 1e4
def geom(S):
    f = np.where(S["type"] == 1)[0]; dz = S["dz"][f]; Cst = S["C"][f].sum(); prof = [Cf(dz[0]), Cf(dz[0] + dz[1]) - Cf(dz[0]), Cst - Cf(dz[0] + dz[1])]; dec = [float(S["C"][f[k]] - prof[k]) for k in range(3)] if len(f) == 3 else None
    return dict(nfib=int(len(f)), dz=dz.tolist(), C=S["C"][f].tolist(), N=S["orgn"][f].tolist(), CN=(S["C"][f] / S["orgn"][f]).tolist(), C_minus_profile=dec, F12=dec[0] if dec else None, F23=(dec[0] + dec[1]) if dec else None, stackT=float(dz.sum()),
                humic_CN=(S["C"][np.where(S["type"] == 2)[0]] / np.maximum(S["orgn"][np.where(S["type"] == 2)[0]], 1e-12)).tolist()[:4])
R["restart_geom"] = {k: geom(snap(S2 / v / "output/restart-sp.nc")) for k, v in NAMES.items()}
R["restart_geom"]["eq"] = geom(snap(S2 / "N2_T_REMAP_A/restart_in/restart-eq.nc"))
# summary lines (run log): give-ups, safety-net events
for k, v in NAMES.items(): R[k]["summary"] = list(summary(S2 / v))
# section 59 and 56 reference values
R["ref"] = dict(s59_CN_star_L2=58.7, s59_CN_star_L3=125.6, s59_obs_L2=254.0, s59_obs_L3=175.1, s56_first_order_net=[0.36, 0.64], s58_netmin_base=0.197)
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/an60.json"), "w"), indent=1)
f3 = lambda x: "-" if x is None else f"{x:.3f}"
print("identity A vs s53B:", json.dumps(idn, default=float))
for k in ("base53B", "A", "B"):
    r = R[k]; print(k, r["name"], "yrs", r["years_complete"], "net ann %.3f augaug %.3f thaw %.3f win %.3f | org ann %s | NPP %.2f GPP %.2f sedgeNPP %.2f sphagNPP %.2f upt %.3f org%% %s AVLN %.3f ORGN %.0f NLOST %.3f NINPUT %.3f SOC %.0f drift %.2f RH %.2f Nres %.1e Cres %.3f" % (
        r["net_annual"], r["net_aug_aug"], r["net_thaw_May_Oct"], r["net_winter_Nov_Apr"], f3(r.get("net_organic_annual")), r["NPP"], r["GPP"], r["NPP_pft"][1], r["NPP_pft"][6], r["uptake"], f3(r["org_share_gram"]), r["AVLN"], r["ORGN"], r["NLOST"], r["NINPUT"], r["SOC"], r["SOC_drift"], r["rh_som"], r["N_resid_max"], r["C_resid_max"]))
    print("   NPP_pft", [round(x, 2) for x in r["NPP_pft"]], "uptake_pft", [round(x, 3) for x in r["uptake_pft"]], "uptake_org_pft", [round(x, 3) for x in r["uptake_org_pft"]], "summary", r.get("summary"))
    if r["layered"]: print("   net layer annual", [round(x, 3) for x in r["net_layer_annual"][:8]], "thaw", [round(x, 3) for x in r["net_layer_thaw_May_Oct"][:8]], "deep", round(r["net_deep_annual"], 3))
for k in ("A", "B"):
    print(k, "layers CN_mean(150-199) / y0 / end / N_mean / C_mean:", [(i, round(R["layers"][k][str(i)]["CN_mean"], 1), R["layers"][k][str(i)]["CN_y0"] and round(R["layers"][k][str(i)]["CN_y0"], 1), R["layers"][k][str(i)]["CN_end"] and round(R["layers"][k][str(i)]["CN_end"], 1), round(R["layers"][k][str(i)]["N_mean"], 2), round(R["layers"][k][str(i)]["C_mean"], 0)) for i in range(1, 6)])
for k, g in R["restart_geom"].items(): print("geom", k, {a: (np.round(b, 2).tolist() if isinstance(b, list) else b) for a, b in g.items()})
