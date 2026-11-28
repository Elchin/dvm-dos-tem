#!/usr/bin/env python3
"""Section 58 figures: fig109 (net min vs first-order prediction, layer contributions, relative changes), fig110 (time series)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("/workspace/hg/nloss/data/micb/an58.json")); F = "/workspace/hg/nloss/figs/"
K = ["base53B", "B1", "m80", "m65"]; lab = {"base53B": "s53 B (RHF_A) x1", "B1": "MICB_B x1 (layered rerun)", "m80": "micbnup x0.8", "m65": "micbnup x0.65"}; col = {"base53B": "0.4", "B1": "k", "m80": "C1", "m65": "C3"}
mic = {"base53B": 2.9876, "B1": 2.9876, "m80": 2.3901, "m65": 1.9420}
fig, ax = plt.subplots(2, 2, figsize=(16, 11))
a = ax[0, 0]; sc = np.array([1.0, 0.8, 0.65]); P = R["pred_A"]
for v, c in (("uni", "C0"), ("avln", "C2"), ("mf_pot", "C4"), ("mf_col", "C5")): a.plot(sc, [P[v]["base"], P[v]["x0.8"], P[v]["x0.65"]], "o--", color=c, label=f"s55 first-order, fixed states, variant {v}")
a.plot(sc, [R[k]["net_annual"] for k in ("base53B", "m80", "m65")], "ks-", lw=2.5, ms=9, label="realised, coupled K3P2 (annual net min, yr 124-173)")
a.plot(sc, [R[k]["net_organic_aug_aug"] for k in ("B1", "m80", "m65")], "r^:", label="realised organic horizon (L0-L4), Aug-Aug")
a.axhspan(0.3, 0.9, color="g", alpha=0.08, label="target band 0.3-0.9"); a.axhline(0.42, color="g", ls=":"); a.set_xlim(1.03, 0.6); a.set_xlabel("micbnup scale (CMT06 2.9876 -> 2.390 -> 1.942; 34-CMT minimum 0.167)"); a.set_ylabel("net N min g N m$^{-2}$ yr$^{-1}$")
e = [np.log(R["m80"]["net_annual"] / R["base53B"]["net_annual"]) / np.log(0.8), np.log(R["m65"]["net_annual"] / R["base53B"]["net_annual"]) / np.log(0.65)]
a.set_title(f"Realised elasticity d ln(net)/d ln(micbnup) = {e[0]:.2f} (x0.8), {e[1]:.2f} (x0.65); first-order prediction -2.9..-6.2\nnet min 0.197 -> {R['m80']['net_annual']:.3f} -> {R['m65']['net_annual']:.3f}: +{100*(R['m80']['net_annual']/R['base53B']['net_annual']-1):.0f}% / +{100*(R['m65']['net_annual']/R['base53B']['net_annual']-1):.0f}%", fontsize=9); a.legend(fontsize=7)
a = ax[0, 1]; w = 0.27; il = np.arange(8)
for i, k in enumerate(("B1", "m80", "m65")): a.bar(il + (i - 1) * w, R[k]["net_layer_annual"][:8], w, color=col[k], label=lab[k])
a.set_xlabel("soil layer index (0 moss, 1-3 fibric, 4 humic, 5+ mineral)"); a.set_ylabel("net N min per layer, g N m$^{-2}$ yr$^{-1}$"); a.legend(fontsize=8)
a.set_title("Where the extra net min appears: layer 1 (+0.012, +0.024) and layer 4 (+0.008, +0.016);\nlayers 2-3 (the N-poor ones) stay at 0.005-0.012", fontsize=9)
a = ax[1, 0]; keys = [("NPP", "NPP"), ("sedge NPP", None), ("Sphag NPP", None), ("uptake", "uptake"), ("sedge uptake", None), ("Sphag uptake", None), ("AVLN", "AVLN"), ("ORGN", "ORGN"), ("NLOST", "NLOST"), ("RH", "rh_som"), ("SOC", "SOC"), ("org share", "org_share_gram")]
def val(r, nm, key):
    return r["NPP_pft"][1] if nm == "sedge NPP" else r["NPP_pft"][6] if nm == "Sphag NPP" else r["uptake_pft"][1] if nm == "sedge uptake" else r["uptake_pft"][6] if nm == "Sphag uptake" else r[key]
x = np.arange(len(keys))
for i, k in enumerate(("m80", "m65")): a.bar(x + (i - 0.5) * 0.38, [100 * (val(R[k], n, kk) / val(R["base53B"], n, kk) - 1) for n, kk in keys], 0.38, color=col[k], label=lab[k])
a.set_xticks(x); a.set_xticklabels([n for n, _ in keys], rotation=40, ha="right", fontsize=8); a.set_ylabel("% change vs s53 B, same years (124-173)"); a.axhline(0, color="k", lw=0.6); a.legend(fontsize=8)
a.set_title("Everything else moves < 2% except Sphagnum NPP/uptake (+12% / +24%) and AVLN (+3.8% / +7.3%)", fontsize=9)
a = ax[1, 1]; a.axis("off")
rows = [("", "s53 B", "x0.8", "x0.65")]
def rr(nm, f, fmt="%.3f"): return (nm,) + tuple(fmt % f(R[k]) if f(R[k]) is not None else "-" for k in ("base53B", "m80", "m65"))
rows += [rr("net min annual", lambda r: r["net_annual"]), rr("net min Aug-Aug", lambda r: r["net_aug_aug"]), rr("organic L0-4 annual", lambda r: r.get("net_organic_annual") if r["layered"] else R["B1"]["net_organic_annual"]), rr("NPP", lambda r: r["NPP"], "%.2f"), rr("sedge NPP", lambda r: r["NPP_pft"][1], "%.2f"),
         rr("uptake", lambda r: r["uptake"]), rr("organic share (gram.)", lambda r: r["org_share_gram"] * 100, "%.1f%%"), rr("AVLN", lambda r: r["AVLN"]), rr("NLOST", lambda r: r["NLOST"]), rr("SOC drift g C/yr", lambda r: r["SOC_drift"], "%.2f"),
         rr("N residual max", lambda r: r["N_resid_max"], "%.1e"), rr("C resid max", lambda r: r["C_resid_max"], "%.3f"), rr("years complete (of 200)", lambda r: r["years_complete"], "%d")]
t = a.table(cellText=rows, loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(9); t.scale(1, 1.5)
a.set_title("Scores (yr 124-173 means; runs stopped at the 35 s wall limit at year ~174-177 of 200)", fontsize=9)
fig.suptitle("Section 58 MICB: single-lever micbnup x0.8 / x0.65 on the s53 B config (K3P2, CMT06 parameter copy), partial runs (cap 0.03 core-h reached)", fontsize=11); fig.tight_layout(); fig.savefig(F + "hg_t2_fig109_micb_net_min.png", dpi=125); plt.close(fig)
fig, ax = plt.subplots(1, 4, figsize=(21, 5))
for k in K:
    S = R[k]["series"]; n = len(S["net"]); y = np.arange(n); kw = dict(color=col[k], label=lab[k], lw=1.4, ls="--" if k == "B1" else "-")
    ax[0].plot(y, S["net"], **kw); ax[1].plot(y, S["AVLN"], **kw); ax[2].plot(y, S["NPP"], **kw); ax[3].plot(y, np.array(S["SOC"]) - S["SOC"][0], **kw)
for a, t in zip(ax, ("net N min (g N m$^{-2}$ yr$^{-1}$)", "AVLN (g N m$^{-2}$)", "NPP (g C m$^{-2}$ yr$^{-1}$)", "SOC pools minus year 0 (g C m$^{-2}$)")): a.set_title(t, fontsize=9); a.set_xlabel("sp year"); a.axvspan(124, 174, color="y", alpha=0.08)
ax[0].legend(fontsize=7); ax[0].set_ylim(0, 0.8)
fig.suptitle("Section 58 MICB: time series of the K3P2 sp runs (shaded = scoring window; MICB_B reproduces s53 B bit for bit)", fontsize=10); fig.tight_layout(); fig.savefig(F + "hg_t2_fig110_micb_series.png", dpi=125); print("ok")
