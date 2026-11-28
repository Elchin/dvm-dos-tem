#!/usr/bin/env python3
"""Section 55 NMDIAG figures from an55.json (OFFLINE first-order estimates from code equations + existing outputs; no model runs).
fig104: mechanism / decomposition (layer N:C vs immobilisation threshold, monthly gross vs immobilisation terms, per-layer net contribution).
fig105: lever ranking (elasticities with variant ranges), required single-lever change to net min 0.42 vs plausible range, feedback check A->B."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = json.load(open("/workspace/hg/nloss/data/nmdiag/an55.json")); F = "/workspace/hg/nloss/figs/"; C = O["consts"]; KAP = C["kappa"]; THAW = C["thaw_months"]; mo = list("JFMAMJJASOND")
cA, cB = "C3", "C0"
fig, ax = plt.subplots(1, 3, figsize=(20, 5.8))
# (a) layer snapshot A: N:C and potential respiration, with the immobilisation threshold a* = kappa*imm
S = O["A"]["uni"]["snapshot"]; n = S["n"]; ok = np.array(S["ok"]); a = np.array(S["a"]); idx = np.arange(n)
pot = {p: np.array(S["pot"][p]) for p in S["pot"]}; bot = np.zeros(n); cols = dict(raw="C2", soma="C1", sompr="C4", somcr="0.5")
for p in ("raw", "soma", "sompr", "somcr"):
    ax[0].bar(idx[ok], pot[p][ok], bottom=bot[ok], color=cols[p], width=0.8, label=f"{p} (share {O['A']['uni']['pool_share_pot'][p]*100:.0f}%)"); bot += pot[p]
ax[0].set_xlabel("soil layer index (0 moss ... 18; restart Dec yr 200, run A)"); ax[0].set_ylabel("potential RH g C (kd*C, env-neutral)"); ax[0].legend(fontsize=7.5, loc="upper right")
a2 = ax[0].twinx(); a2.plot(idx[ok], a[ok], "k.-", lw=0.8, label="layer N:C (ORGN/C)"); imm = O["A"]["uni"]["c"]; im_lo, im_hi = 0.0044, 0.0075
for im, ls in ((0.0044, ":"), (0.012, "--")): a2.axhline(KAP * im, color="m", ls=ls, lw=1, label=f"threshold kappa*imm, imm={im}")
a2.set_ylabel("N:C (g/g)"); a2.set_yscale("log"); a2.legend(fontsize=7.5, loc="center right")
ax[0].set_title("Layers below the N:C threshold are net immobilisers (negative branch, weight 1/(a*nmincnsoil));\nC:N 254/175 layers 2-3 hold 32% of potential RH", fontsize=9)
# (b) monthly G, I, net
x = np.arange(len(THAW)); w = 0.2
for j, (k, col) in enumerate((("A", cA), ("B", cB))):
    mfp = O[k]["mf_pot"]; lo = np.minimum.reduce([np.array(O[k][v]["G_m"]) for v in ("mf_pot", "mf_col", "uni", "avln")]); hi = np.maximum.reduce([np.array(O[k][v]["G_m"]) for v in ("mf_pot", "mf_col", "uni", "avln")])
    lI = np.minimum.reduce([np.array(O[k][v]["I_m"]) for v in ("mf_pot", "mf_col", "uni", "avln")]); hI = np.maximum.reduce([np.array(O[k][v]["I_m"]) for v in ("mf_pot", "mf_col", "uni", "avln")])
    g = np.array(mfp["G_m"])[THAW]; i = np.array(mfp["I_m"])[THAW]
    ax[1].bar(x + (j * 2) * w - 0.3, g, w, color=col, alpha=0.9, label=f"{k} gross term G (mean-field; bars = range of 4 variants)", yerr=[g - lo[THAW], hi[THAW] - g], capsize=2, error_kw=dict(lw=0.7))
    ax[1].bar(x + (j * 2 + 1) * w - 0.3, i, w, color=col, alpha=0.45, hatch="//", label=f"{k} immobilisation term I", yerr=[i - lI[THAW], hI[THAW] - i], capsize=2, error_kw=dict(lw=0.7))
    ax[1].plot(x + (j * 2 + 0.5) * w - 0.3, np.array(O["natexp_A_to_B"]["net_" + k])[THAW], "k_", ms=14, mew=2, label="measured net min" if j == 0 else None)
ax[1].set_xticks(x); ax[1].set_xticklabels([mo[m] for m in THAW]); ax[1].set_ylabel("g N m$^{-2}$ month$^{-1}$"); ax[1].legend(fontsize=6.5)
ax[1].set_title(f"Thawed-season gross vs immobilisation terms (net = G - I). I/G: A {min(O['A'][v]['I_over_G'] for v in ('mf_pot','mf_col','uni','avln')):.2f}-{max(O['A'][v]['I_over_G'] for v in ('mf_pot','mf_col','uni','avln')):.2f}, B {min(O['B'][v]['I_over_G'] for v in ('mf_pot','mf_col','uni','avln')):.2f}-{max(O['B'][v]['I_over_G'] for v in ('mf_pot','mf_col','uni','avln')):.2f}", fontsize=9)
# (c) per-layer net contributions (thawed months), A and B, two variants
nl = O["A"]["uni"]["snapshot"]["n"]; xx = np.arange(nl); ww = 0.2
for j, (k, v, col, hat) in enumerate((("A", "uni", cA, None), ("A", "avln", cA, "//"), ("B", "uni", cB, None), ("B", "avln", cB, "//"))):
    ax[2].bar(xx + (j - 1.5) * ww, O[k][v]["net_layer"], ww, color=col, alpha=0.9 if hat is None else 0.45, hatch=hat, label=f"{k} imm distribution '{v}'")
ax[2].axhline(0, color="k", lw=0.6); ax[2].set_xlabel("soil layer index"); ax[2].set_ylabel("net N min, May-Oct sum, g N m$^{-2}$"); ax[2].legend(fontsize=7)
ax[2].set_title("Net min by layer (layer model calibrated to monthly net min): thin high-C:N layers immobilise,\nlayers 1 and 4+ mineralise", fontsize=9)
fig.suptitle("Section 55 NMDIAG: mechanism of N immobilisation vs gross mineralisation (OFFLINE first-order estimates from code + existing s53/s54 outputs, years 150-199; not model runs)", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig104_nmdiag_mechanism.png", dpi=130); plt.close(fig)
# ---- fig105
SUM = O["summary"]; LEV = ["micbnup", "kn2", "nmincnsoil", "propftos(decay)", "kdc_all", "kdc_sompr", "kdc_raw", "litter_cn", "lcclnc", "kdc_soma", "kdc_somcr"]
lab = {"micbnup": "micbnup", "kn2": "kn2", "nmincnsoil": "nmincnsoil", "propftos(decay)": "propftos (decay)", "kdc_all": "kdc all pools", "kdc_sompr": "kdc sompr", "kdc_raw": "kdc raw", "litter_cn": "litter C:N (via kd)", "lcclnc": "lcclnc (via kd)", "kdc_soma": "kdc soma", "kdc_somcr": "kdc somcr"}
fig, ax = plt.subplots(1, 3, figsize=(20, 6.2))
order = sorted(LEV, key=lambda l: -np.mean([abs(SUM["A"][l]["e_min"]) + abs(SUM["A"][l]["e_max"]), abs(SUM["B"][l]["e_min"]) + abs(SUM["B"][l]["e_max"])]))
y = np.arange(len(order))[::-1]
for j, (k, col) in enumerate((("A", cA), ("B", cB))):
    mid = np.array([(SUM[k][l]["e_min"] + SUM[k][l]["e_max"]) / 2 for l in order]); lo = np.array([SUM[k][l]["e_min"] for l in order]); hi = np.array([SUM[k][l]["e_max"] for l in order])
    ax[0].barh(y + (0.2 if j == 0 else -0.2), mid, 0.38, color=col, xerr=[mid - lo, hi - mid], capsize=2, label=f"run {k} (bar = mid, whisker = range of 4 structural variants)")
ax[0].set_yticks(y); ax[0].set_yticklabels([lab[l] for l in order]); ax[0].axvline(0, color="k", lw=0.6); ax[0].set_xlabel("elasticity d ln(net min)/d ln(param) at fixed states"); ax[0].legend(fontsize=7)
ax[0].set_title("Ranking of levers on net min (first-order, years 150-199)\nstates fixed: AVLN stock and soil N:C would respond (see notes)", fontsize=9)
# required change (A and B) with plausibility flags
PR = O["param_ranges_34_CMTs"]; C6 = PR["CMT06"]; key = {"micbnup": "micbnup", "kn2": "kn2", "nmincnsoil": "nmincnsoil", "propftos(decay)": "propftos", "litter_cn": None, "lcclnc": "lcclnc", "kdc_all": None, "kdc_sompr": "kdcsompr", "kdc_raw": "kdcrawc"}
rl = ["micbnup", "kn2", "nmincnsoil", "propftos(decay)", "lcclnc", "litter_cn", "kdc_all", "kdc_sompr", "kdc_raw"]; yy = np.arange(len(rl))[::-1]
for j, (k, col) in enumerate((("A", cA), ("B", cB))):
    for yi, l in zip(yy, rl):
        q = SUM[k][l]; lo, hi = q["req_min"], q["req_max"]; off = 0.2 if j == 0 else -0.2
        ax[1].plot([lo, hi], [yi + off] * 2, color=col, lw=6, solid_capstyle="butt", alpha=0.8)
        pk = key[l]; out = False
        if pk: lo_p, hi_p = PR[pk]; out = (C6[pk] * hi > hi_p * 1.0001) or (C6[pk] * lo < lo_p) or (lo_p == hi_p)
        if l in ("kdc_all", "kdc_sompr", "kdc_raw"): out = True
        if out and j == 0: ax[1].text(max(hi, 1) * 1.08, yi + 0.2, {"kn2": "no CMT precedent (kn2 identical in all 34)", "kdc_all": "RH x2.1-2.3", "kdc_sompr": "RH +85-130%", "kdc_raw": "RH +110-300%", "nmincnsoil": "above max of 34 CMTs (30.3)", "lcclnc": "above max of 34 CMTs (115)"}.get(l, "outside plausible"), fontsize=6.5, color="darkred", va="center")
ax[1].axvline(1, color="k", lw=0.8); ax[1].set_xscale("log"); ax[1].set_yticks(yy); ax[1].set_yticklabels([lab[l] for l in rl]); ax[1].set_xlabel("single-lever scale factor to reach net min 0.42 g N/yr (A red, B blue; range over 4 variants)")
ax[1].set_title("Required change per lever. Plausible = within the 34 CMTs of the repo parameter set (kn2 identical in all 34;\nnmincnsoil max 30.3; lcclnc max 115); kdc/litter levers also change RH / litter C:N strongly", fontsize=8.5)
# (c) feedback check A->B
N = O["natexp_A_to_B"]; x = np.arange(len(THAW)); w = 0.27
ax[2].bar(x - w, np.array(N["net_A"])[THAW], w, color=cA, label="A measured"); ax[2].bar(x, np.array(N["fixed_state_pred_net_B"])[THAW], w, color="0.6", label="B predicted, states fixed (net ~ RH ratio)"); ax[2].bar(x + w, np.array(N["net_B"])[THAW], w, color=cB, label="B measured")
ax[2].set_xticks(x); ax[2].set_xticklabels([mo[m] for m in THAW]); ax[2].set_ylabel("net min g N m$^{-2}$ month$^{-1}$"); ax[2].legend(fontsize=7)
ax[2].set_title(f"Feedback check A->B (rh_frozen_mode 1): RH May-Oct {N['RH_thaw_A']:.0f} -> {N['RH_thaw_B']:.0f} g C. Fixed-state net {N['thaw_A']:.3f} -> {N['thaw_pred']:.3f}\nrealised {N['thaw_real']:.3f}: AVLN {N['AVLN_A']:.2f} -> {N['AVLN_B']:.2f}, immobilisation rises; first-order sign is overturned", fontsize=8.5)
fig.suptitle("Section 55 NMDIAG: lever ranking, required change, and feedback check (OFFLINE first-order estimates, not model runs; diagnostic, not adopted)", fontsize=10)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig105_nmdiag_levers.png", dpi=130); print("ok")
