#!/usr/bin/env python3
"""Item 1 scoring: reading A (A) vs unscaled start (U), same binary binPR1, fresh pr10 + eq65 (75 yr total; NOT equilibrium).
Writes data/item1_scores.json, data/item1_table.md, figures fig1-fig3. Calibration-expert's list."""
import json, re, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = Path.home() / "tem-dev/panarctic_ready"; R = P / "runs"; OUT = Path(sys.argv[1]); (OUT / "data").mkdir(parents=True, exist_ok=True)
def v(run, name, freq="yearly"):
    d = nc.Dataset(R / run / "output" / f"{name}_{freq}_eq.nc"); a = d[name][:]
    return np.ma.filled(a[..., 0, 0].astype(float), np.nan)
def rst(run, f):
    d = nc.Dataset(R / run / "output" / f); return {k: np.ma.filled(d[k][:].astype(float), np.nan)[0, 0] for k in d.variables if d[k].ndim >= 2}
def runlog(run):
    t = (R / run / "run.log").read_text()
    sn = sum(int(x) for x in re.findall(r"soil_safetynet_events=(\d+)", t)); gu = sum(int(x) for x in re.findall(r"veg_integrator_giveups=(\d+)", t))
    csv = R / run / "output/integrator_safety_net.csv"; rows = max(0, len(csv.read_text().strip().splitlines()) - 1) if csv.exists() else 0
    return dict(safetynet_events=sn, veg_giveups=gu, safetynet_csv_rows=rows, exit=re.findall(r"EXIT_CODE=(\d+)", t)[-1])
def score(run):
    s = {}
    r0 = rst(run, "restart-pr.nc"); typ = r0["TYPEsoil"]; dz = r0["DZsoil"]
    C0 = r0["rawc"] + r0["soma"] + r0["sompr"] + r0["somcr"]; N0 = r0["orgn"]; ok = (C0 > 0) & (N0 > 0) & np.isfinite(C0)
    cn0 = C0[ok] / N0[ok]
    s["y0_cn_min"], s["y0_cn_max"] = float(cn0.min()), float(cn0.max()); s["y0_C_total"] = float(np.nansum(C0[ok])); s["y0_N_total"] = float(np.nansum(N0[ok]))
    s["y0_C_by_type"] = {int(t): float(np.nansum(C0[ok & (typ == t)])) for t in (0, 1, 2, 3)}
    SOC = np.nansum(v(run, "SOC"), axis=1); MINEC = v(run, "MINEC"); ORGN = np.nansum(v(run, "ORGN"), axis=1); AVLN = v(run, "AVLN")
    AVLNt = np.nansum(AVLN, axis=1); GPP = v(run, "GPP"); NPP = v(run, "NPP"); n = len(GPP); s["years"] = n
    s["SOC_y0"], s["SOC_end"] = float(SOC[0]), float(SOC[-1]); s["SOC_drift"] = float(SOC[-1] - SOC[0])
    s["MINEC_y0"], s["MINEC_end"] = float(MINEC[0]), float(MINEC[-1]); s["MINEC_drift"] = float(MINEC[-1] - MINEC[0])
    s["GPP_last10"], s["NPP_last10"] = float(GPP[-10:].mean()), float(NPP[-10:].mean())
    VEGC, DEADC, DWDC = v(run, "VEGC"), v(run, "DEADC"), v(run, "DWDC"); RH = v(run, "RHSOM"); RH = np.nansum(RH, axis=1) if RH.ndim > 1 else RH
    RHD = v(run, "RHDWD"); DOC = v(run, "DOCLOST"); DOC = np.nansum(DOC, axis=1) if DOC.ndim > 1 else DOC
    Ceco = VEGC + DEADC + DWDC + SOC; flux = NPP - RH - RHD - np.nan_to_num(DOC)
    res = np.diff(Ceco) - flux[1:]; s["C_closure_resid_mean"] = float(np.mean(res)); s["C_closure_resid_maxabs"] = float(np.max(np.abs(res)))
    VEGN, DEADN, DWDN = v(run, "VEGNTOT"), v(run, "DEADN"), v(run, "DWDN"); Neco = VEGN + DEADN + DWDN + ORGN + AVLNt
    NIN, NLO = v(run, "NINPUT"), v(run, "NLOST"); resN = np.diff(Neco) - (NIN - NLO)[1:]
    s["N_closure_resid_mean"] = float(np.mean(resN)); s["N_closure_resid_maxabs"] = float(np.max(np.abs(resN)))
    s["Ncol_soil_y0"], s["Ncol_soil_end"] = float((ORGN + AVLNt)[0]), float((ORGN + AVLNt)[-1]); s["Ncol_soil_drift"] = s["Ncol_soil_end"] - s["Ncol_soil_y0"]
    s["Neco_drift"] = float(Neco[-1] - Neco[0])
    soc_l = v(run, "SOC")[-1]; orgn_l = v(run, "ORGN")[-1]; ty = v(run, "LAYERTYPE")[-1]
    dep = v(run, "LAYERDEPTH", "monthly")[-1]; dzm = v(run, "LAYERDZ", "monthly")[-1]
    hz = {}
    for t, nm in ((0, "moss"), (1, "fibric"), (2, "humic"), (3, "mineral")):
        m = (ty == t) & (orgn_l > 0); hz[nm] = float(np.nansum(soc_l[m]) / np.nansum(orgn_l[m])) if m.any() else None
    im = np.where(ty == 3)[0]; hz["first_mineral"] = float(soc_l[im[0]] / orgn_l[im[0]]) if len(im) else None
    s["CN_last_year"] = hz; s["CN_profile_last"] = [[float(dep[i] + dzm[i] / 2), float(soc_l[i] / orgn_l[i]) if orgn_l[i] > 0 else None, int(ty[i])] for i in range(len(ty)) if np.isfinite(ty[i]) and ty[i] >= 0]
    rE = rst(run, "restart-eq.nc"); rf = np.nansum(np.where(rE["rootfrac"] > 0, rE["rootfrac"], 0), axis=0)  # (rootlayer,)
    nroot = int(np.max(np.nonzero(rf > 0)[0]) + 1) if (rf > 0).any() else 0
    av = AVLN[-1]; idx = np.arange(len(av))
    s["AVLN_split_last"] = dict(moss=float(np.nansum(av[ty == 0])), organic=float(np.nansum(av[(ty == 1) | (ty == 2)])),
                                unrooted=float(np.nansum(av[idx >= nroot])), total=float(np.nansum(av)), n_root_layers=nroot)
    s.update(runlog(run))
    T = v(run, "TLAYER", "monthly"); D = v(run, "LAYERDEPTH", "monthly"); DZ = v(run, "LAYERDZ", "monthly")
    t5 = np.array([np.interp(0.05, (D[m] + DZ[m] / 2)[np.isfinite(T[m])], T[m][np.isfinite(T[m])]) for m in range(T.shape[0])]).reshape(-1, 12)
    s["T5_JJA_last10"] = float(t5[-10:, 5:8].mean()); s["T5_DJF_last10"] = float(t5[-10:, [0, 1, 11]].mean())
    ALD = v(run, "ALD"); s["ALD_last10"] = float(np.nanmean(ALD[-10:]))
    s["_series"] = dict(SOC=SOC.tolist(), MINEC=MINEC.tolist(), ORGN=ORGN.tolist(), AVLN=AVLNt.tolist(), NPP=NPP.tolist(), GPP=GPP.tolist())
    return s
S = {r: score(r) for r in ("I1_T06U", "I1_T06A", "I1_B31U", "I1_B31A")}
json.dump({k: {kk: vv for kk, vv in x.items()} for k, x in S.items()}, open(OUT / "data/item1_scores.json", "w"), indent=1)
keys = ["y0_cn_min", "y0_cn_max", "y0_C_total", "y0_N_total", "SOC_y0", "SOC_end", "SOC_drift", "MINEC_y0", "MINEC_end", "MINEC_drift", "GPP_last10", "NPP_last10",
        "C_closure_resid_mean", "C_closure_resid_maxabs", "Ncol_soil_y0", "Ncol_soil_end", "Ncol_soil_drift", "Neco_drift", "N_closure_resid_mean", "N_closure_resid_maxabs",
        "safetynet_events", "safetynet_csv_rows", "veg_giveups", "T5_JJA_last10", "T5_DJF_last10", "ALD_last10"]
L = ["| metric | T06 U (unscaled) | T06 A (reading A) | B31 U | B31 A |", "|---|---|---|---|---|"]
f = lambda x: ("%.4g" % x) if isinstance(x, float) else str(x)
for k in keys: L.append("| %s | %s |" % (k, " | ".join(f(S[r][k]) for r in ("I1_T06U", "I1_T06A", "I1_B31U", "I1_B31A"))))
for h in ("moss", "fibric", "humic", "mineral", "first_mineral"): L.append("| C:N last yr %s | %s |" % (h, " | ".join(f(S[r]["CN_last_year"][h]) for r in ("I1_T06U", "I1_T06A", "I1_B31U", "I1_B31A"))))
for h in ("moss", "organic", "unrooted", "total", "n_root_layers"): L.append("| AVLN last yr %s | %s |" % (h, " | ".join(f(S[r]["AVLN_split_last"][h]) for r in ("I1_T06U", "I1_T06A", "I1_B31U", "I1_B31A"))))
(OUT / "data/item1_table.md").write_text("\n".join(L) + "\n"); print("\n".join(L))
fig, ax = plt.subplots(2, 3, figsize=(14, 7))
for i, (site, nm) in enumerate((("T06", "Toolik CMT06"), ("B31", "Bog CMT31"))):
    for j, var in enumerate(("SOC", "ORGN", "NPP")):
        for tag, col in (("U", "#999"), ("A", "#1a7")):
            ax[i, j].plot(S[f"I1_{site}{tag}"]["_series"][var], color=col, label={"U": "unscaled start", "A": "reading A start"}[tag])
        ax[i, j].set_title(f"{nm}: {var}"); ax[i, j].set_xlabel("eq year (after pr10)")
ax[0, 0].legend(fontsize=8); fig.suptitle("PANREADY fig 2: reading A vs unscaled start, fresh pr10+eq65 (75 yr, NOT equilibrium), binPR1"); fig.tight_layout()
fig.savefig(OUT / "figures/panready_fig2_item1_drift.png", dpi=105)
fig, ax = plt.subplots(1, 2, figsize=(11, 5.5))
for i, (site, nm) in enumerate((("T06", "Toolik CMT06"), ("B31", "Bog CMT31"))):
    for tag, col in (("U", "#999"), ("A", "#1a7")):
        pr = [p for p in S[f"I1_{site}{tag}"]["CN_profile_last"] if p[1] is not None]
        ax[i].plot([p[1] for p in pr], [p[0] for p in pr], "o-", color=col, ms=3, label=f"{tag} last yr")
    ax[i].axvspan(36, 79, color="#fc9", alpha=0.3, label="humic diag 36-79"); ax[i].axvspan(19, 23, color="#9cf", alpha=0.4, label="1st mineral diag 19-23")
    ax[i].invert_yaxis(); ax[i].set_ylim(3, 0); ax[i].set_xlabel("C:N"); ax[i].set_ylabel("layer mid depth (m)"); ax[i].set_title(nm)
ax[0].legend(fontsize=8); fig.suptitle("PANREADY fig 3: C:N by layer, last of 65 eq years (diagnostic only)"); fig.tight_layout()
fig.savefig(OUT / "figures/panready_fig3_item1_cn_profile.png", dpi=105)
