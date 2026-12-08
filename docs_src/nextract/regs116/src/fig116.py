#!/usr/bin/env python3
"""§116 step 6 summary + fig220: CMT05 (Toolik cell, tussock) REF vs RI, 300 yr. Reads an102_s116_{150,300}.json, an116_{150,300}.json and the site outputs."""
import json, sys, math, numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
D = Path.home() / "tem-dev/nextract/wt/docs_src/nextract/regs116"; S = Path.home() / "tem-dev/hg_t2/sites2"; F = Path.home() / "tem-dev/nextract/wt/docs_src/figures_hg_t2"
def m(a): a = np.array(a, float); return np.where((np.abs(a) > 1e20) | (a < -9000), np.nan, a)
def lay(s):
    C = sum(m(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:])[:, :, 0, 0] for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); N = m(nc.Dataset(S / s / "output/ORGN_yearly_eq.nc")["ORGN"][:])[:, :, 0, 0]
    return C, N
out = {}
for w in ("150", "300"):
    a = json.load(open(D / f"an102_s116_{w}.json")); r = a["ref"]; v = a["N2_T_R116_T_RI"]; b = json.load(open(D / f"an116_{w}.json")); f = b["RI"]; R = b["REF"]
    out[w] = dict(DIN_ref=r["DIN"], DIN_ri=v["DIN"], G2_DIN_pct=(v["DIN"] / r["DIN"] - 1) * 100 if r["DIN"] else float("nan"), DON_ref=r.get("DON"), DON_ri=v.get("DON"), DON_drop_pct=(1 - v["DON"] / r["DON"]) * 100 if r.get("DON") else None,
                  gates={k: bool(x) for k, x in v["gates"].items()}, score8=v["score8"], npp_pct=f["npp_vs_ref_pct"], gpp_pct=f["gpp_vs_ref_pct"], rh_pct=f["rh_vs_ref_pct"], U_pct=f["U_vs_ref_pct"],
                  soc13_pct=f["soc13_vs_ref_pct"], soc46_pct=f["soc46_vs_ref_pct"], cn_end_RI=f["cn_end"], cn_end_REF=R["cn_end"], L3_fitA=f["fit_layers"][2]["A"], fitA_layers=[x["A"] for x in f["fit_layers"]],
                  exit79=[x["exit79_yr"] for x in f["fit_layers"]], reinit_N=f["reinit_N"], drift_RI=f["Ndrift_pct_per100"], drift_REF=R["Ndrift_pct_per100"], traj_RI=f["traj_bulk"], traj_REF=R["traj_bulk"])
C1, N1 = lay("N2_T_R116_T_REF"); C2, N2 = lay("N2_T_R116_T_RI")
cnR = C1[:, 1:4] / N1[:, 1:4]; cnI = C2[:, 1:4] / N2[:, 1:4]
rise = {f"L{i+1}": dict(y1=float(cnI[0, i]), max=float(np.nanmax(cnI[:, i])), first_yr_20pct=(int(np.argmax(cnI[:, i] > 1.2 * cnI[0, i])) + 1) if (cnI[:, i] > 1.2 * cnI[0, i]).any() else None) for i in range(3)}
band = dict(RI_min=float(np.nanmin(cnI[50:, :])), RI_max=float(np.nanmax(cnI[50:, :])), REF_min=float(np.nanmin(cnR[50:, :])), REF_max=float(np.nanmax(cnR[50:, :])))
out["rise20_diag"] = rise; out["orgCN_band_y51_300"] = band
json.dump(out, open(D / "data/s116_cmt05_summary.json", "w"), indent=1, default=float)
for w in ("150", "300"):
    o = out[w]; print(w, "DIN ref %.4g ri %.4g DON ref %s ri %s" % (o["DIN_ref"], o["DIN_ri"], o["DON_ref"], o["DON_ri"]), "G2 DIN %+.2f%% DONdrop %s gates_failed %s score8 a=%s b=%.3f(%s) c=%.3f(%s) carried=%s | NPP %+.1f GPP %+.1f Rh %+.1f U %+.1f | SOC13 %+.1f SOC46 %+.1f | cnRI %s cnREF %s | fitA %s exit79 %s | reinitN %.1f drift RI %.2f REF %.2f" % (
        o["G2_DIN_pct"], None if o["DON_drop_pct"] is None else round(o["DON_drop_pct"], 2), [k for k, x in o["gates"].items() if not x], o["score8"]["a"], o["score8"]["b_CNorg_ratio"], o["score8"]["b"], o["score8"]["c_orgugg_ratio"], o["score8"]["c"], o["score8"]["carried"],
        o["npp_pct"], o["gpp_pct"], o["rh_pct"], o["U_pct"], o["soc13_pct"], o["soc46_pct"], o["cn_end_RI"][:6], o["cn_end_REF"][:6], [round(x, 1) for x in o["fitA_layers"]], o["exit79"], o["reinit_N"], o["drift_RI"], o["drift_REF"]))
print("rise20", rise); print("band y51-300", band)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); t = np.arange(1, cnR.shape[0] + 1)
for i, c in enumerate(("C0", "C1", "C2")):
    ax[0].plot(t, cnR[:, i], c, ls="--", lw=1, label=f"REF L{i+1}"); ax[0].plot(t, cnI[:, i], c, lw=1.6, label=f"RI L{i+1}")
ax[0].axhspan(36, 79, color="0.92", zorder=0); ax[0].axhline(79, color="k", lw=.6, ls=":"); ax[0].set(xlabel="year", ylabel="organic layer C:N", title="CMT05 (Toolik cell) organic C:N, band 36–79"); ax[0].legend(fontsize=7, ncol=2)
ax[1].plot(t, np.nansum(C1[:, 4:7], 1), "k--", label="REF"); ax[1].plot(t, np.nansum(C2[:, 4:7], 1), "C3", label="RI"); ax[1].set(xlabel="year", ylabel="g C m$^{-2}$", title="L4–L6 SOC"); ax[1].legend()
o1, o3 = out["150"], out["300"]; lab = ["G2 DIN % (REF DIN=0 → n/a)" if math.isnan(o1["G2_DIN_pct"]) else "G2 DIN %", "NPP %", "L4–L6 SOC %", "L1–L3 SOC %"]
x = np.arange(4); v1 = [np.nan_to_num(o1["G2_DIN_pct"]), o1["npp_pct"], o1["soc46_pct"], o1["soc13_pct"]]; v3 = [np.nan_to_num(o3["G2_DIN_pct"]), o3["npp_pct"], o3["soc46_pct"], o3["soc13_pct"]]
ax[2].bar(x - .2, v1, .4, label="y51–150"); ax[2].bar(x + .2, v3, .4, label="y201–300"); ax[2].axhline(0, color="k", lw=.6)
for yv, xs in ((1.8, 0), (-3, 1), (5, 2), (-5, 2)): ax[2].plot([xs - .45, xs + .45], [yv, yv], "r:", lw=1)
ax[2].set_xticks(x); ax[2].set_xticklabels(lab, fontsize=8); ax[2].set(ylabel="RI vs REF (%)", title="carry: %s / %s (G5 band fails)" % (o1["score8"]["carried"], o3["score8"]["carried"])); ax[2].legend(fontsize=8)
fig.suptitle("§116 fig220: RI candidate at a second CMT (CMT05 tussock, Toolik grid cell, same climate) vs REF, 300 yr, binR116b", fontsize=10); fig.tight_layout()
p = F / "hg_t2_fig220_s116_cmt05_ri.png"; assert not p.exists(); fig.savefig(p, dpi=110); print("FIG", p)
