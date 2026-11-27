#!/usr/bin/env python3
"""Section 39 figures from the NX4 diagnostic lines (Toolik-prod, binP29DIAG4).
fig78: veg give-ups per PFT x month-of-year (v2 = NX4_NOFIX sp50, v3 sp200, both as give-ups per year) and the negative pool.
fig79: v2 debit relative to the PFT's whole N stock (cut / (labn + sum strn)) through time, v3 sp200, and pre-give-up strn0."""
import re, sys, collections
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else "/workspace/hg/nloss/data/nextract3/dataN5"; O = sys.argv[2] if len(sys.argv) > 2 else "/workspace/hg/nloss/figs"
PN = ["Decid", "Sedges", "Grasses", "Forbs", "Lichens", "Feather", "Sphag"]
def load(f):
    G, C = [], []
    for l in open(f):
        if l.startswith("NX4GU"):
            a, b = l.split(" PRE ", 1); pre = b.split(" POST ", 1)[0]
            d = dict(re.findall(r"(\w+)=(\S+)", a)); d["pre"] = {k: float(v) for k, v in re.findall(r"(\w+)=(\S+)", pre)}; G.append(d)
        elif l.startswith("NX4CUT"): C.append({k: float(v) for k, v in re.findall(r"(\w+)=(\S+)", l)})
    return G, C
G3, C3 = load(f"{D}/N2_T_D4V3.nx4.txt"); G2, C2 = load(f"{D}/N2_T_D4V2.nx4.txt")
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
for k, (G, ny, t) in enumerate(((G2, 50, "v2 (pre-fix, sp 50 yr)"), (G3, 200, "v3 (floor fix, sp 200 yr)"))):
    H = np.zeros((7, 12))
    for g in G: H[int(g["ip"]), int(g["mo"])] += 1.0 / ny
    im = ax[k].imshow(H, aspect="auto", cmap="magma_r", vmin=0, vmax=1); ax[k].set_yticks(range(7)); ax[k].set_yticklabels(PN)
    ax[k].set_xticks(range(12)); ax[k].set_xticklabels("JFMAMJJASOND"); ax[k].set_title(f"veg give-ups per year: {t}\n(total {len(G)/ny:.1f}/yr; 1 = every year)", fontsize=9)
plt.colorbar(im, ax=ax[1], fraction=0.04)
cats = ["LABN", "STRN0"]; w = 0.38
for j, (G, ny, lab, c) in enumerate(((G2, 50, "v2", "tab:red"), (G3, 200, "v3", "tab:blue"))):
    for q, cat in enumerate(cats):
        v = [sum(1 for g in G if int(g["ip"]) == ip and g["pool"] == cat) / ny for ip in range(7)]
        ax[2].barh(np.arange(7) + (j - .5) * w, v, w, left=None if q == 0 else [sum(1 for g in G if int(g["ip"]) == ip and g["pool"] == "LABN") / ny for ip in range(7)],
                   color=c, alpha=1.0 if q == 0 else 0.45, label=f"{lab} {cat}<0")
ax[2].set_yticks(range(7)); ax[2].set_yticklabels(PN); ax[2].invert_yaxis(); ax[2].set_xlabel("give-ups per year"); ax[2].legend(fontsize=7); ax[2].set_title("negative pool at the rejected step", fontsize=9)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig78_ne5_giveups_pft.png", dpi=130)
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
for ip in range(7):
    c = [x for x in C3 if int(x["ip"]) == ip]
    if not c: continue
    ax[0].scatter([x["m"] / 12 for x in c], [x["cut"] / max(x["labn0"] + x["strnall0"], 1e-9) for x in c], s=5, label=PN[ip])
ax[0].axhline(1, color="k", ls=":"); ax[0].set_yscale("log"); ax[0].set_ylim(1e-3, 3); ax[0].set_xlabel("spin-up year"); ax[0].legend(fontsize=7, markerscale=2, ncol=2)
ax[0].set_ylabel("v2 debit / PFT N stock (labn + Σ strn)"); ax[0].set_title("v3 Toolik-prod: debit vs N stock (>1: the debit wipes out all tissue N)", fontsize=9)
for ip in (2, 3, 0):
    g = [x for x in G3 if int(x["ip"]) == ip]
    ax[1].plot([int(x["m"]) / 12 for x in g], [x["pre"]["strn0"] for x in g], ".", ms=2, label=f"{PN[ip]} strn0 before give-up")
ax[1].axhline(0, color="k", lw=.6); ax[1].set_xlabel("spin-up year"); ax[1].set_ylabel("leaf structural N (g N m$^{-2}$)")
ax[1].set_title("v3: leaf structural N negative -> rejected at t=0 every month (frozen PFT)", fontsize=9); ax[1].legend(fontsize=7, markerscale=4)
fig.tight_layout(); fig.savefig(f"{O}/hg_t2_fig79_ne5_debit_vs_stock.png", dpi=130); print("ok")
