#!/usr/bin/env python3
"""Section 58 analysis (MICB): micbnup x1 (layered baseline rerun) / x0.8 / x0.65 on the section 53 B config, years 0-174 of sp200 (all three runs hit the 35 s wall limit
at year ~175; no restart-sp.nc, no run-end summary), compared with N2_T_RHF_A (= section 53 B, full 200 yr) over the SAME years. Window years 124-173 (last 50 complete in all runs).
Read-only on outputs. -> dataN2/an58.json"""
import json, numpy as np, sys, os
exec(open(os.path.expanduser("~/tem-dev/hg_t2/src/rhf/an54.py")).read().split("def run(name):")[0])
YA, YB = 124, 174          # window [YA, YB) in sp years (0-based), complete in all runs
NAMES = {"base53B": "N2_T_RHF_A", "B1": "N2_T_MICB_B", "m80": "N2_T_MICB_8", "m65": "N2_T_MICB_65"}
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
# identity: layered baseline rerun vs section 53 B (RHF_A) over complete years
dA, dB = S2 / NAMES["base53B"], S2 / NAMES["B1"]; n = R["B1"]["years_complete"]; idn = {}
for v in ("NPP", "VEGC", "GPP", "AVLN", "NLOST", "NINPUT", "SOMPR", "SOMCR", "SOMA", "SOMRAWC", "NUPTAKEST", "NUPTAKEORG", "ORGN", "DEADC", "RHDWD"):
    a, b = raw(dA, v)[0][:n], raw(dB, v)[0][:n]; idn[v] = bool(np.array_equal(a, b, equal_nan=True)) if a.shape == b.shape else None
for v in ("RHSOM",):
    a, b = monthly(dA, v)[:n * 12], monthly(dB, v)[:n * 12]; idn[v + "_monthly"] = bool(np.array_equal(a, b, equal_nan=True))
a = monthly(dA, "NETNMIN")[:n * 12]; b = monthly(dB, "NETNMIN")[:n * 12]; bs = np.nansum(b, 1); idn["NETNMIN_monthly_col_vs_layersum_maxabs"] = float(np.nanmax(np.abs(a - bs))); idn["NETNMIN_monthly_col_vs_layersum_maxrel"] = float(np.nanmax(np.abs(a - bs) / (np.abs(a) + 1e-12)))
a = monthly(dA, "NIMMOB")[:n * 12]; b = monthly(dB, "NIMMOB")[:n * 12]; idn["NIMMOB_monthly_col_vs_layersum_maxabs"] = float(np.nanmax(np.abs(a - np.nansum(b, 1))))
R["identity_B1_vs_s53B"] = idn
pr = json.load(open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/an58pred.json")))["A"]
R["pred_A"] = {v: {"base": pr[v]["base_total"], "x0.8": pr[v]["pred_micb"]["0.8"], "x0.65": pr[v]["pred_micb"]["0.65"]} for v in ("uni", "avln", "mf_pot", "mf_col")}
R["window"] = [YA, YB - 1]; R["micbnup"] = {"base": 2.9876472, "x0.8": 2.39011776, "x0.65": 1.94197068, "min_34CMT": 0.167, "max_34CMT": 5.995}
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/an58.json"), "w"), indent=1)
f3 = lambda x: "-" if x is None else f"{x:.3f}"
print("identity B1 vs s53B:", idn)
for k in ("base53B", "B1", "m80", "m65"):
    r = R[k]; print(k, r["name"], "yrs", r["years_complete"], "net ann %.3f augaug %.3f thaw %.3f win %.3f | org ann %s augaug %s | NPP %.2f GPP %.2f sedgeNPP %.2f upt %.3f org%% %s AVLN %.3f ORGN %.0f NLOST %.3f NINPUT %.3f SOC %.0f drift %.2f RH %.2f Nres %.1e Cres %.3f" % (
        r["net_annual"], r["net_aug_aug"], r["net_thaw_May_Oct"], r["net_winter_Nov_Apr"], f3(r.get("net_organic_annual")), f3(r.get("net_organic_aug_aug")), r["NPP"], r["GPP"], r["NPP_pft"][1], r["uptake"], f3(r["org_share_gram"]), r["AVLN"], r["ORGN"], r["NLOST"], r["NINPUT"], r["SOC"], r["SOC_drift"], r["rh_som"], r["N_resid_max"], r["C_resid_max"]))
    print("   NPP_pft", [round(x, 2) for x in r["NPP_pft"]], "uptake_pft", [round(x, 3) for x in r["uptake_pft"]], "cnn", {a: round(b, 4) for a, b in r["cnn_diag"].items()})
    if r["layered"]: print("   net layer annual", [round(x, 3) for x in r["net_layer_annual"][:8]], "deep", round(r["net_deep_annual"], 3), "nimmob layer", [round(x, 2) for x in r["nimmob_layer_annual"][:8]])
