#!/usr/bin/env python3
"""§95 figures: fig189 deep frozen ORGN gain = ungated deep-C humic->mineral transfer (item 1); fig190 300-yr §8 scoring with/without n_sink_budget (item 3)."""
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
D = json.load(open("data/dataN95_deep_offt.json")); L = [l for l in D["layers"] if l["type"] == 3]
z = np.array([l["z"] + l["dz"] / 2 for l in L]); dn = np.array([l["dN_per_m_yr"] for l in L]); dc = np.array([l["dC_per_m_yr"] for l in L]); th = np.array([l["thaw_months"] for l in L])
RH = {3: 313.07, 4: 59.54, 6: 24.77, 8: 3.568, 9: 3.593, 12: 3.498, 17: 3.394, 18: 2.742}   # g C per m per yr, from diag rh_* sums (sec95 read)
fig, ax = plt.subplots(1, 3, figsize=(15, 5.2))
ax[0].plot(dn * 1000, z, "o-", label="75-yr run (T1+T2 off-budget, diag)"); ax[0].axvline(30.3, c="r", ls=":", label="CK last 1000 yr: 30.3"); ax[0].axvline(27.5, c="C0", ls=":")
for zi, t, x in zip(z, th, dn * 1000):
    if t > 0: ax[0].text(x + 2, zi, "thawed %d/900 mo" % t, fontsize=7, va="center")
ax[0].invert_yaxis(); ax[0].set_xlabel("dORGN per m of layer (g N m-1 per 1000 yr)"); ax[0].set_ylabel("layer mid depth (m)"); ax[0].set_xlim(-100, 60)
ax[0].set_title("Mineral-layer ORGN change: uniform +27.5 g/m/kyr\nin every frozen layer (netnmin 0, nimmob 0, roots 0)", fontsize=9); ax[0].legend(fontsize=7, loc="lower left")
fr = [l for l in L if l["thaw_months"] == 0 and l["il"] in RH]
il = [l["il"] for l in fr]; dC = [l["dC_per_m_yr"] for l in fr]; rh = [RH[i] for i in il]; inC = [a + b for a, b in zip(dC, rh)]; ratio = [c / l["dN_per_m_yr"] for c, l in zip(inC, fr)]
x = np.arange(len(il)); ax[1].bar(x - .2, inC, .4, label="inferred input C = dC + RH"); ax[1].bar(x + .2, [-r for r in rh], .4, label="frozen RH (rhmoistfrozen)"); ax[1].plot(x, dC, "k^", label="net dC")
for i, r in enumerate(ratio): ax[1].text(i, inC[i] + .1, "C:N in %.0f" % r, ha="center", fontsize=8)
ax[1].axhline(0, c="k", lw=.5); ax[1].set_xticks(x, ["L%d" % i for i in il]); ax[1].set_ylabel("g C per m of layer per yr"); ax[1].legend(fontsize=7, loc="lower right")
ax[1].set_title("Frozen-layer C budget: input arrives at C:N ~107\n= humic donor (L3 C:N 106); C respired, N kept (netnmin ts-gated)", fontsize=9)
ax[2].axis("off"); ax[2].set_title("Mechanism (Soil_Bgc.cpp deepCarbonTransfer)")
ax[2].text(0, 1, "deep_carbon 1 (CK), d2m_transfer_gate 0 (default):\n step 2) humic -> mineral: deepc_d2mf of each humic pool\n increment moves into the top deepc_xtopmlthick = 5.2 m\n by thickness share dz/mtot, N at the donor C:N\n (Soil_Bgc.cpp 'mineral receivers' branch,\n  del_orgn[il] += dcaddfrac * d2m_orgn),\n no thaw gate -> frozen layers receive.\n\nper-layer N budget, frozen layer:\n dORGN = ltrfln(0) - netnmin(0) + del_orgn(d2m)\n        - org uptake(0) - DON(0, below drain)\n\n75-yr run: 0.0275 g N m-1 yr-1 x 5.2 m = 0.143 g N m-2 yr-1\n into mineral, 0.127 into permafrost layers (z > 0.85 m);\n C 2.98 g C m-1 yr-1 (15.5 g C m-2 yr-1).\nCK net N gain 0.099 g N m-2 yr-1: the transfer is\nlarger than the whole gain (organic layers lose N).\n\nfix exists, default off: d2m_transfer_gate 1\n(thaw-gated receivers, Koven 2013 / CLM5);\nsecond issue: frozen RH (~3.5 g C m-1 yr-1) without\nN release (getNetmin ts-gated) -> deep C:N falls (L18 9.1).", family="monospace", fontsize=7.6, va="top")
fig.tight_layout(); fig.savefig("hg_t2_fig189_s95_deepN_mechanism.png", dpi=130)
A = json.load(open("data/dataN95_score300.json")); B = json.load(open("data/dataN95_score300_nobudget.json"))
arms = [("T1 r=0.3+T2\n+budget", A["N2_T_R95_S_TTB"]), ("T1 r=0.3+T2\nno budget (§91)", B["N2_T_R91_P_R03T2"]), ("T2+budget", A["N2_T_R95_S_T2B"]), ("T2\nno budget (§91)", B["N2_T_R91_P_T2"]), ("T1 r=0.3\nno budget (§91)", B["N2_T_R91_P_R03"])]
fig, ax = plt.subplots(1, 4, figsize=(17, 4.8))
for k, (key, lo, hi, tt, inv) in enumerate([("a_dU_rel", -0.05, 0.05, "(a) implied uptake U, rel. to P0", False), ("b_CNorg_ratio", 0.95, 1.05, "(b) organic C:N / P0 (lower = better)", True), ("c_orgugg_ratio", None, 1.10, "(c) organic AVLN ug/g / P0", False)]):
    v = [o["score8"][key] for _, o in arms]; cols = [{"improved": "C2", "neutral": "C7", "worse": "C3"}[o["score8"]["abc"[k]]] for _, o in arms]
    ax[k].bar(range(len(arms)), v, color=cols); ax[k].set_xticks(range(len(arms)), [a for a, _ in arms], fontsize=7, rotation=35, ha="right")
    if lo is not None: ax[k].axhline(lo, ls="--", c="k", lw=.7)
    ax[k].axhline(hi, ls="--", c="k", lw=.7); ax[k].set_title(tt, fontsize=9)
    for i, x in enumerate(v): ax[k].text(i, x, "%.3f" % x, ha="center", va="bottom", fontsize=7)
    if key == "b_CNorg_ratio": ax[k].set_ylim(0.85, 1.07)
    if key == "a_dU_rel": ax[k].axhline(0, c="k", lw=.5)
ax[3].axis("off"); ax[3].set_title("yrs 201-300 vs P0 (green improved, grey neutral, red worse)", fontsize=9)
txt = "%-22s %6s %6s %5s %7s %s\n" % ("arm", "events", "NPP", "DIN", "carried", "gates failed")
for a, o in arms: txt += "%-22s %6d %6.1f %5.3f %7s %s\n" % (a.replace("\n", " ")[:22], o["events"]["integrator_safety_net.csv"], o["NPP"], o["DIN"], o["score8"]["carried"], ",".join(k for k, v in o["gates"].items() if not v) or "-")
txt += "%-22s %6s %6.1f %5.3f\n" % ("P0 (reference)", "0", A["ref"]["NPP"], A["ref"]["DIN"])
txt += "\nbudget arms: binR94, n_sink_budget 1, ORGN fallback;\n§91 arms: binR91 (G4 not evaluated: N/A)"
ax[3].text(0, .95, txt, family="monospace", fontsize=7.5, va="top")
fig.tight_layout(); fig.savefig("hg_t2_fig190_s95_score300.png", dpi=130)
