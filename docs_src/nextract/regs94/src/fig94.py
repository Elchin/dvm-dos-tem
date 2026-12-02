#!/usr/bin/env python3
"""§94 figures: fig187 safety-net events (item 1 + item 2) and n_sink_budget ON vs OFF; fig188 B2 rethink: CK per-layer C:N and B2a/B2b increments."""
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
D = "data/"; S = json.load(open(D + "dataN94_sinkbud.json")); B = json.load(open(D + "dataN94_b2a.json"))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
lab = ["T1 only\n(r=0.3)", "T2 only", "T1+T2\nbudget off", "T1+T2\nbudget on"]
ev = {"Jun L2": [0, 0, 62, 0], "Jul L3": [0, 0, 16, 0], "Aug L4": [0, 0, 3, 0], "Aug L6": [0, 0, 33, 0]}
b = np.zeros(4)
for k, v in ev.items(): ax[0].bar(lab, v, bottom=b, label=k); b += v
for i, t in enumerate(b): ax[0].text(i, t + 2, "%d" % t, ha="center", fontweight="bold")
ax[0].set_ylabel("safety-net events in 75 yr"); ax[0].set_title("Negative-AVLN safety-net events (75 yr from CK)"); ax[0].legend(fontsize=8); ax[0].set_ylim(0, 135)
k = ["NPP", "NUPTAKEST", "NUPTAKELAB", "NUPTAKEORG", "AVLN", "NLOST"]
rel = [100 * (S["ON"][x] / S["OFF"][x] - 1) for x in k]; ax[1].barh(k, rel, color=["C2" if r >= 0 else "C3" for r in rel]); ax[1].axvline(0, c="k", lw=.6)
for i, r in enumerate(rel): ax[1].text(r, i, " %+.1f%%" % r, va="center", fontsize=8)
ax[1].set_xlabel("ON vs OFF, 75-yr mean (%)"); ax[1].set_title("n_sink_budget 1 vs off (T1 r=0.3 + T2)")
g0, g1 = S["OFF"]["gate"], S["ON"]["gate"]; rows = [("gain g N/m2/yr", g0["gain"], g1["gain"]), ("residual mean", g0["residual_mean"], g1["residual_mean"]), ("residual max|.|", g0["residual_max_abs"], g1["residual_max_abs"]), ("soil N drift %/100y", g0["soilN_drift"], g1["soilN_drift"]), ("soil C drift %/100y", g0["soilC_drift"], g1["soilC_drift"])]
ax[2].axis("off"); ax[2].set_title("N budget closure, yr 1-75 (gate85)")
txt = "%-20s %11s %11s\n" % ("", "OFF", "ON") + "\n".join("%-20s %11.3g %11.3g" % r for r in rows) + "\n%-20s %11s %11s" % ("closure", g0["closure"], g1["closure"]) + "\n\nbit-identity, switch off (binR94):\n  vs binR91 P0 yr 1-75: all .nc + CSV identical\n  (restart = yr-75 vs yr-300 state, n/a)\n  vs §92 D1 (T1+T2): identical incl. restart\nFATAL check (n_sink_budget 1, no T1/T2): exit 1"
ax[2].text(0, 1, txt, family="monospace", fontsize=8.5, va="top")
fig.tight_layout(); fig.savefig("hg_t2_fig187_s94_sinkbudget.png", dpi=130)
L = [l for l in B["layers"] if l["type"] > 0]; z = [l["top"] + l["dz"] / 2 for l in L]; cn = [l["CN"] for l in L]
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
ax[0].semilogx(cn, z, "o-"); ax[0].invert_yaxis()
for t, c in ((18.9, "C1"), (21, "C3"), (22.5, "C1"), (24.6, "C4")): ax[0].axvline(t, ls="--", c=c, lw=.8)
ax[0].axhline(B["maxALD_last100"], c="b", lw=.8); ax[0].axhline(B["B2a_limit_m"], c="k", lw=.8); ax[0].axhline(B["top_mineral_m"], c="brown", lw=.8)
ax[0].text(25, B["maxALD_last100"] - .03, "max ALD %.2f m" % B["maxALD_last100"], fontsize=8, color="b"); ax[0].text(25, B["B2a_limit_m"] - .03, "B2a limit (max ALD + 0.5)", fontsize=8); ax[0].text(25, B["top_mineral_m"] - .03, "top mineral", fontsize=8, color="brown")
ax[0].set_xlabel("C:N (CK end state, log)"); ax[0].set_ylabel("layer mid depth (m)"); ax[0].set_title("CK per-layer soil C:N; dashed = Koyama 18.9/21/22.5, 24.6")
tg = ["18.9", "21.0", "22.5", "24.6"]; act = []; pf = []
for t in tg:
    c = float(t); a = sum(l["C"] / c - l["ORGN"] for l in B["layers"] if l["type"] == 3 and l["top"] < B["maxALD_last100"]); act.append(a); pf.append(B["increments"][t]["B2a"] - a)
rest = [B["increments"][t]["B2b_rest"] for t in tg]; x = np.arange(4)
ax[1].bar(x, act, label="B2a active (top < max ALD)"); ax[1].bar(x, pf, bottom=act, label="B2a permafrost (max ALD .. +0.5 m)"); ax[1].bar(x, rest, bottom=np.add(act, pf), label="B2b rest (deep mineral)")
for i in range(4): ax[1].text(i, act[i] + pf[i] + rest[i] + 60, "full %.0f\nB2a %.0f" % (act[i] + pf[i] + rest[i], act[i] + pf[i]), ha="center", fontsize=8)
ax[1].axhline(5036, c="r", ls=":"); ax[1].text(-.4, 5100, "§93 estimate +5036 (from init params, C 175000)", color="r", fontsize=8)
ax[1].set_xticks(x, ["18.9\n(Koyama lo)", "21\n(headline)", "22.5\n(Koyama hi)", "24.6\n(whole soil)"]); ax[1].set_ylabel("mineral ORGN increment (g N/m2)"); ax[1].set_ylim(0, 5600)
ax[1].set_title("Increment from CK end state (mineral C 96264)"); ax[1].legend(fontsize=8, loc="center right")
fig.tight_layout(); fig.savefig("hg_t2_fig188_s94_b2a_increment.png", dpi=130)
print([round(a) for a in act], [round(p) for p in pf], [round(r) for r in rest])
