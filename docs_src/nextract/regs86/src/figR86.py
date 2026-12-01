#!/usr/bin/env python3
"""§86 figures: 168 restart hand-over attribution (first divergence by field, B2/B3 vs B/B4); 169 mode-1 rebuild vs F1SPIN baseline (N budget, gate, net min vs 0.42)."""
import json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1]; O = sys.argv[2]
d = {k: json.load(open(f"{D}/dataN86_{k}.json")) for k in ("dB", "dB2", "dB3", "dB4")}
cfg = {"dB": "B: union restart, nothing dropped", "dB2": "B2: 6 vars dropped (bnf + puddle)", "dB3": "B3: 4 bnf_* vars dropped", "dB4": "B4: puddle vars dropped"}
fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"width_ratios": [1.3, 1]})
a = ax[0]; fs = {}
for k in d:
    for f, v in d[k]["first_by_field"].items():
        if "fleaf" in f: continue
        fs.setdefault(f, {})[k] = v[0]
names = sorted(fs, key=lambda f: (min(fs[f].values()), f)); y = np.arange(len(names))
for k, c, mk in (("dB2", "tab:red", "o"), ("dB3", "tab:blue", "x")):
    a.scatter([fs[f].get(k, np.nan) for f in names], y, c=c, marker=mk, s=40, label=cfg[k])
a.set_yticks(y); a.set_yticklabels([n.replace("S.", "") for n in names], fontsize=6); a.invert_yaxis(); a.set_xlim(235, 265); a.set_xlabel("sp-year day of first differing value (vs in-process sp, same dump)")
a.set_title("a  Cascade: LAI, fpc, swthfl day 243; transpiration 244; snow/radiation 256-260 (B, B4: none)", fontsize=9); a.legend(fontsize=7, loc="lower right"); a.grid(alpha=.3)
a = ax[1]; lab = list(cfg.values()); first = []
for k in d:
    v = [x[0] for f, x in d[k]["first_by_field"].items() if "fleaf" not in f]; first.append(min(v) if v else np.nan)
a.bar(range(4), [f if f == f else 0 for f in first], color=["0.7", "tab:red", "tab:blue", "0.7"])
for i, f in enumerate(first): a.text(i, (f if f == f else 0) + 3, "identical" if f != f else "day %d" % f, ha="center", fontsize=8)
a.set_xticks(range(4)); a.set_xticklabels(["B\nunion", "B2\n6 dropped", "B3\n4 bnf_*\ndropped", "B4\npuddle\ndropped"], fontsize=8); a.set_ylim(0, 300); a.set_ylabel("first non-fleaf divergence (day)")
a.set_title("b  The four bnf_* previous-year variables carry it", fontsize=9); a.grid(alpha=.3, axis="y")
fig.suptitle("Fig 168 (§86 item 1): restart hand-over, which state differs. pr10/eq12, bnf_scheme 3, X3-style missing memory = B3", fontsize=10); fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig168_restart_handover_attribution.png", dpi=130); plt.close(fig)
m = json.load(open(f"{D}/dataN86_m.json")); B = m["baseline_F1SPIN_legacy"]; M = m["mode1_BNF0.6"]; nm = m["netmin"]
fig, ax = plt.subplots(2, 3, figsize=(15, 8)); x = np.arange(0, 1000, 10) + 1
for a, v, t in ((ax[0, 0], "NLOST", "N lost, g N m-2 yr-1"), (ax[0, 1], "ORGN", "ORGN, g N m-2"), (ax[0, 2], "NPP", "NPP, g C m-2 yr-1")):
    a.plot(x, B["series"][v], c="0.4", label="F1SPIN baseline (legacy rescale)"); a.plot(x, M["series"][v], c="tab:red", lw=1, label="mode 1 rebuild (BNF 0.6)"); a.set_title(t, fontsize=9); a.set_xlabel("eq year (every 10th)"); a.grid(alpha=.3)
ax[0, 0].legend(fontsize=7)
W = ["y1-100", "y101-200", "y401-500", "y801-900", "y901-1000"]; a = ax[1, 0]; w = 0.38; i = np.arange(5)
a.bar(i - w / 2, [B[k]["gain_over_input"] for k in W], w, color="0.5", label="baseline"); a.bar(i + w / 2, [M[k]["gain_over_input"] for k in W], w, color="tab:red", label="mode 1"); a.axhline(0.05, c="k", ls="--", lw=1); a.text(4.4, 0.055, "0.05 converged", ha="right", fontsize=7)
a.set_xticks(i); a.set_xticklabels(W, fontsize=7); a.set_title("gain / NINPUT (every window FAIL the gate)", fontsize=9); a.legend(fontsize=7); a.grid(alpha=.3)
a = ax[1, 1]; a.bar(i - w / 2, [B[k]["soilC_drift"] for k in W], w, color="0.5"); a.bar(i + w / 2, [M[k]["soilC_drift"] for k in W], w, color="tab:red"); a.axhspan(-0.5, 0.5, color="g", alpha=.2); a.set_xticks(i); a.set_xticklabels(W, fontsize=7); a.set_title("soil C drift, %/100 yr (gate ±0.5)", fontsize=9); a.grid(alpha=.3)
a = ax[1, 2]; b = nm["baseline_probe_BL_y5-24"]["L1_5"]; mm = nm["mode1_BNF0.6_M_y900-999"]["L1_5"]
a.bar([0, 1], [b["net_raw"], b["net_post"]], color=["0.5", "0.75"]); a.bar([2.5, 3.5], [mm["net_post"], mm["net_raw"]], color=["tab:red", "salmon"]); a.axhline(0.42, c="k", ls="--"); a.text(3.6, 0.43, "target 0.42", ha="right", fontsize=8)
for xx, v in ((0, b["net_raw"]), (1, b["net_post"]), (2.5, mm["net_post"]), (3.5, mm["net_raw"])): a.text(xx, v + 0.01, "%.3f" % v, ha="center", fontsize=8)
a.set_xticks([0, 1, 2.5, 3.5]); a.set_xticklabels(["legacy\nnet_raw\n(scored)", "legacy\npost", "mode 1\noutput\n(scored)", "mode 1\nnet_raw"], fontsize=7); a.set_ylim(0, 0.5); a.set_title("net N min L1-5, g N m-2 yr-1 (locked rule)", fontsize=9); a.grid(alpha=.3, axis="y")
fig.suptitle("Fig 169 (§86 item 3): scored n_rescale_mode 1 F1 rebuild (pr100 + eq1000, BNF 0.6 as written) vs F1SPIN baseline. Mode 1 does not change the equilibrium; 0.42 not reached", fontsize=10); fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig169_mode1_rebuild_scored.png", dpi=130); plt.close(fig)
