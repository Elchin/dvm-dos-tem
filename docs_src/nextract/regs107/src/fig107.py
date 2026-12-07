"""§107 figs: fig210 restart prechecks (identities + T1 r=0.3 50+50); fig211 L4–L6 N budget (existing output)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path(__file__).parent; O = H / "figs"; O.mkdir(exist_ok=True)
T = json.load(open(H / "data/dataN107_T1_5050.json")); B = json.load(open(H / "data/dataN107_L46_budget.json"))
# ---- fig210
fig, ax = plt.subplots(1, 2, figsize=(12.6, 4.9))
a = ax[0]
labs = ["6a doctest suite\n664 cases", "6b ID10 vs §101 REF\n(F1–F5,dbg = 0)", "6b ID1 vs §104 Bon\n(F1–F4 on, F5 0)", "6b U107 vs U85\n(default cfg, all off)", "6d A vs L\nyrs 1–50", "6d B vs L\nyrs 51–100 + restart", "6d energy B vs L\n31 cols × 18250 d"]
n = [664, 61, 123, 106, 53, 123, 31]; d = [1, 0, 0, 0, 0, 0, len(T["energy_B_vs_Ltail"]["differ"])]
x = np.arange(len(n)); a.barh(x, [1] * len(n), color="tab:green")
a.barh(x, [dd / nn for dd, nn in zip(d, n)], color="tab:red")
for i, (nn, dd) in enumerate(zip(n, d)): a.text(1.02, i, f"{nn - dd}/{nn}", va="center", fontsize=8)
a.set(yticks=x, xlim=(0, 1.25), xticks=[], title="§107 step 1: prechecks (green = identical / passed)")
a.set_yticklabels([l.replace("\n", " ") for l in labs], fontsize=7.5); a.invert_yaxis()
a.text(0.01, -0.12, "suite: 1 failed case = test_d2mgate_v5q expects gate 3 to be FATAL\n(gate 3 added in §98; stale test, not a regression)", transform=a.transAxes, fontsize=7, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
a = ax[1]; i = np.arange(10); R = T["restart"]
a.plot(i, R["A50"]["queue_pft0"], "x:", color="tab:gray", label="A end yr 50 (hand-over), growingttime %.3f" % R["A50"]["growingttime"])
a.plot(i, R["L100"]["queue_pft0"], "o-", color="tab:green", lw=2.5, label="L end yr 100, %.3f" % R["L100"]["growingttime"])
a.plot(i, R["B50"]["queue_pft0"], "s--", color="tab:blue", lw=1.2, label="B (F1–F5) end yr 100 = L")
a.set(xticks=i, xlabel="growingttimeA queue index (0 = newest)", ylabel="degree-days", ylim=(220, 300), title="6d T1 r=0.3 + gate 3 50+50: growingttime queue (PFT 0)")
a.text(0.02, 0.03, "CK seed at L/A start: %.2f (F5 off; year-1 stale seed kept)\nhand-over: rtfrozendays 111, rtdpgdd 267.023 -> 0 (F5); prvltrfcnque 12/layer (F4)" % R["CK"]["growingttime"], transform=a.transAxes, fontsize=7.5, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
a.legend(fontsize=7.5, loc="upper right")
fig.tight_layout(); p = O / "hg_t2_fig210_s107_restart_prechecks.png"; assert not p.exists(); fig.savefig(p, dpi=130); print(p)
# ---- fig211
b = B["B2a_A246L46"]; cn = np.array(b["CN_L4_6"], float); yr = np.arange(cn.shape[0])
fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.8))
a = ax[0]
def rmed(v, w=11):
    return np.array([np.nanmedian(v[max(0, j - w // 2):j + w // 2 + 1]) for j in range(len(v))])
for k, c in zip(range(3), ("tab:brown", "tab:orange", "tab:purple")):
    a.plot(yr, cn[:, k], color=c, lw=0.5, alpha=0.35); a.plot(yr, rmed(cn[:, k]), color=c, lw=1.8, label=f"L{4 + k} (11-yr running median)")
a.text(0.35, 0.03, "faint: raw per-index values; spikes = layer re-indexing\n(a fibric/humic layer briefly at that index)", transform=a.transAxes, fontsize=7)
a.axhline(29.73, color="k", ls="--", lw=1); a.text(5, 30.3, "nmincnsoil 29.73 (decomposition fixed point, k≈0)", fontsize=7.5)
a.axhline(46.4, color="tab:green", ls=":", lw=1); a.text(5, 46.9, "fibric L1–L3 C:N 46.4 (source of transfer, yr 299)", fontsize=7.5)
a.axhline(24.6, color="gray", ls=":", lw=1); a.text(150, 23.2, "B2a warm-start target 24.6", fontsize=7.5)
a.set(xlabel="year of §103 B2a arm A246L46", ylabel="layer C:N (SOM C / ORGN)", title="B2a L4–L6 C:N relaxes to 41–44", ylim=(20, 50)); a.legend(fontsize=8, loc="center right")
a = ax[1]; prof = np.array(b["CN_last_L0_9"], float); typ = b["LAYERTYPE_last"]; tn = {0: "moss", 1: "fibric", 2: "humic", 3: "mineral"}
a.barh(np.arange(1, 10), prof[1:10], color=["tab:green" if typ[k] == 1 else "tab:orange" if typ[k] == 2 else "tab:brown" for k in range(1, 10)])
for k in range(1, 10): a.text(prof[k] + 0.5, k, f"{prof[k]:.1f} ({tn[typ[k]]})", va="center", fontsize=7.5)
a.axvline(29.73, color="k", ls="--", lw=1); a.invert_yaxis(); a.set(xlim=(0, 60), xlabel="C:N at yr 299", ylabel="layer index", title="profile: L4–L6 sit just below the fibric source;\nL8 (below input reach) ≈ nmincnsoil")
a = ax[2]
tags = [("B2a_A246L46", "B2a A246L46"), ("gate3_CK_G3T", "gate-3 CK (G3T)"), ("T1_r03_G3", "T1 r=0.3 + g3")]
yrs = 300.0; w = 0.18; xs = np.arange(4)
for j, (k, lab) in enumerate(tags):
    r = B[k]; vals = [r["NINPUT_last20mean"], r["nleach_sum_over"] / yrs, r["nleach_sum_drain"] / yrs, r["DONLOST_last20mean"]]
    a.bar(xs + (j - 1) * w, vals, w, label=lab)
a.set(xticks=xs, ylabel="g N m$^{-2}$ yr$^{-1}$", title="column N in/out (DIN drainage ≈ 4e-5 g/m²/yr)")
a.set_xticklabels(["N input\n(last 20 yr)", "DIN loss overland\n(layer 0, 300-yr mean)", "DIN loss drainage\n(300-yr mean)", "DON loss\n(last 20 yr)"], fontsize=7.5)
a.legend(fontsize=7.5)
a.text(0.4, 0.62, "plant N uptake (last 20 yr): %.2f / %.2f / %.2f" % tuple(B[k]["NUPTAKE_last20mean"] for k, _ in tags), transform=a.transAxes, fontsize=7.5)
fig.suptitle("§107 step 2 (no runs): L4–L6 N budget from existing output — input/transfer C:N sets the 41–44 attractor; decomposition alone pulls to ≤ 29.7", fontsize=10.5)
fig.tight_layout(); p = O / "hg_t2_fig211_s107_L46_Nbudget.png"; assert not p.exists(); fig.savefig(p, dpi=130); print(p)
