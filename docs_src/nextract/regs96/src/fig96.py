#!/usr/bin/env python3
"""§96 figures: fig191 gate-on controls (d2m_transfer_gate 1, +rh_frozen_mode 1) vs P0; fig192 sink-budget fallback counter and tau sensitivity."""
import json, csv, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
M = json.load(open("data/dataN96_gate_mineral_matched.json")); G = json.load(open("data/dataN96_gate.json"))
fig, ax = plt.subplots(1, 3, figsize=(16, 5.4)); cols = {"P0": "k", "G1": "C0", "G1R": "C3"}; lab = {"P0": "P0 (gate 0)", "G1": "gate 1", "G1R": "gate 1 + rh_frozen_mode 1"}
for k in ("P0", "G1", "G1R"):
    r = M[k]; z = [x["top_ck"] + x["dz"] / 2 for x in r]
    ax[0].plot([x["dN_per_m_kyr"] for x in r], z, "o-", c=cols[k], label=lab[k], ms=4)
    ax[1].plot([x["dC_per_m_yr"] for x in r], z, "o-", c=cols[k], label=lab[k], ms=4)
for a in ax[:2]: a.invert_yaxis(); a.axhline(0.85, c="grey", lw=.6, ls=":"); a.axvline(0, c="k", lw=.5); a.set_ylabel("CK layer mid depth (m), mineral layers matched by order")
ax[0].set_xlim(-250, 120); ax[0].set_xlabel("dORGN per m of layer (g N m-1 per 1000 yr), 300 yr"); ax[0].legend(fontsize=8); ax[0].set_title("Frozen mineral N gain: 25.8 -> 0.000 with gate 1", fontsize=10)
ax[1].set_xlim(-5, 18); ax[1].set_xlabel("dC per m of layer (g C m-1 yr-1), 300 yr"); ax[1].set_title("Frozen layers still lose C (-1.25 g C/m/yr) in BOTH gate arms:\nrh_frozen_mode 1 does not stop deep frozen RH", fontsize=10)
ax[2].axis("off"); ax[2].set_title("yrs 201-300 (column N: 300-yr change from CK end state 2362.8)", fontsize=9)
rows = [("NPP g C/m2/yr", "NPP_201_300", "%.1f"), ("ALD m", "ALD_201_300", "%.3f"), ("soil C g/m2", "soilC_201_300", "%.0f"), ("MINEC drift %/100y", "MINEC_drift", "%.2f"), ("CN_org", "CN_org_201_300", "%.1f")]
t = "%-22s %9s %9s %9s\n" % ("", "P0", "gate1", "gate1+rhf")
for n, k, f in rows: t += "%-22s %9s %9s %9s\n" % (n, f % G["P0"][k], f % G["G1"][k], f % G["G1R"][k])
t += "%-22s %9.4f %9.4f %9.4f\n" % ("net N gain g/m2/yr", G["P0"]["gate201_300"]["gain"], G["G1"]["gate201_300"]["gain"], G["G1R"]["gate201_300"]["gain"])
t += "%-22s %9s %9s %9s\n" % ("closure", G["P0"]["gate201_300"]["closure"], G["G1"]["gate201_300"]["closure"], G["G1R"]["gate201_300"]["closure"])
t += "%-22s %9.1f %9.1f %9.1f\n" % ("column N end", G["P0"]["column_N_end"], G["G1"]["column_N_end"], G["G1R"]["column_N_end"])
orgN = {"P0": 102.3, "G1": 128.6, "G1R": 147.3}; orgC = {"P0": 10507, "G1": 11683, "G1R": 14062}; th = {"P0": 0.239, "G1": 0.263, "G1R": 0.313}
t += "%-22s %9.1f %9.1f %9.1f\n" % ("organic N end (105.7)", orgN["P0"], orgN["G1"], orgN["G1R"])
t += "%-22s %9.0f %9.0f %9.0f\n" % ("organic C end (10559)", orgC["P0"], orgC["G1"], orgC["G1R"])
t += "%-22s %9.3f %9.3f %9.3f\n" % ("organic thick m (.241)", th["P0"], th["G1"], th["G1R"])
t += "\ngate 1 keeps the blocked transfer in the humic\ndonor (Soil_Bgc.cpp: donor removal x f, f = thawed\nreceiver thickness / 5.2 m ~ 0.1): organic C and N\nbuild up, organic layer thickens, ALD -8 %, NPP +11 %\n(+18 % with rh_frozen_mode 1): physics change from\nyear 0 (energy day 177) -> G3/G4-type changes.\nfrozen-layer C:N drift -5.7 to -6.6 %/kyr in all arms."
ax[2].text(0, .97, t, family="monospace", fontsize=7.6, va="top")
fig.tight_layout(); fig.savefig("hg_t2_fig191_s96_gate_controls.png", dpi=130)
T = json.load(open("data/dataN96_tau.json")); S5 = json.load(open("data/dataN95_score300.json"))
arms = [("tau 0.1", T["N2_T_R96_U_T01"]), ("tau 0.2 (§95)", S5["N2_T_R95_S_TTB"]), ("tau 0.5", T["N2_T_R96_U_T05"])]
fig, ax = plt.subplots(1, 4, figsize=(17, 4.6))
lay = {"rx L1": 5e-05, "rx L2": 0.00421, "rx L3": 7e-05, "rx L4": 1e-05, "rx L6": 3e-05, "T2 L1": 0.00036, "T2 L2": 0.00065, "T2 L3": 8e-05}
ax[0].bar(list(lay), [v * 1000 for v in lay.values()], color=["C1" if k.startswith("rx") else "C4" for k in lay]); ax[0].set_ylabel("mg N m-2 yr-1 taken from ORGN")
ax[0].set_title("n_sink_budget ORGN fallback (25 yr, T1 r=0.3+T2):\nrx 4.38 + T2 1.09 = 5.47 mg N/m2/yr (all in Jun/Jul/Aug)", fontsize=9); ax[0].tick_params(axis="x", labelsize=7, rotation=45)
for k, (key, lo, hi, tt) in enumerate([("a_dU_rel", -0.05, 0.05, "(a) dU/U vs P0"), ("b_CNorg_ratio", 0.95, 1.05, "(b) CN_org / P0"), ("c_orgugg_ratio", None, 1.10, "(c) org ug/g / P0")]):
    v = [o["score8"][key] for _, o in arms]; c = [{"improved": "C2", "neutral": "C7", "worse": "C3"}[o["score8"]["abc"[k]]] for _, o in arms]
    ax[k + 1].bar([a for a, _ in arms], v, color=c); ax[k + 1].axhline(hi, ls="--", c="k", lw=.7)
    if lo is not None: ax[k + 1].axhline(lo, ls="--", c="k", lw=.7)
    for i, x in enumerate(v): ax[k + 1].text(i, x, "%.3f" % x, ha="center", va="bottom", fontsize=8)
    ax[k + 1].set_title(tt + ("   carried: " + "/".join("Y" if o["score8"]["carried"] else "N" for _, o in arms) if k == 0 else ""), fontsize=9)
    if key == "b_CNorg_ratio": ax[k + 1].set_ylim(0.85, 1.07)
    if key == "a_dU_rel": ax[k + 1].axhline(0, c="k", lw=.5)
fig.tight_layout(); fig.savefig("hg_t2_fig192_s96_fallback_tau.png", dpi=130)
