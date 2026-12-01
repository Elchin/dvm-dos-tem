import json, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T = os.path.expanduser("~/tem-dev/hg_t2/"); R = json.load(open(T + "dataN2/an67a.json")); G = json.load(open(T + "dataN2/an67g.json")); C = json.load(open(T + "dataN2/an67c.json")); Z = np.load(T + "dataN2/an67b_series.npz")
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]
# ---------------- figure 126: C:N audit
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw=dict(width_ratios=[1.15, 1]))
a = ax[0]
items = [("Kielland 1990 wet sedge O2\n(Atigun, 39.6 %C / 1.1 %N)", 39.6 / 1.1, "C0"), ("Kielland tussock O2\n(47.5 %C / 0.63 %N)", 47.5 / 0.63, "C0"), ("Mack 2004 MAT, depth-weighted\nSOM C:N (text)", 26, "C0"), ("Shaver ch. 5 Fig 5.6, MAT bulk soil\n(8700 gC / 355 gN)", 8700 / 355, "C0"), ("McKane 1997 t0 soil (assumed)\n(15120 / 792.6)", 15120 / 792.6, "C0"),
         ("pyddt CMT06 bulk target (given)", 21, "C7"), ("model F1 shallow layers 1-3", G["F1"]["cn_layers"][1:4], "C3"), ("model F1 deep layers 4-8", G["F1"]["cn_layers"][4:9], "C3"), ("model B1 (moss off) layers 1-3", G["B1"]["cn_layers"][1:4], "C1"), ("model B5 (moss on) layers 1-3", G["B5"]["cn_layers"][1:4], "C1"), ("model B5 deep layers 4-8", G["B5"]["cn_layers"][4:9], "C1")]
for i, (n, v, c) in enumerate(items):
    v = float(np.mean(v)) if isinstance(v, list) else v; a.barh(len(items) - 1 - i, v, color=c); a.text(v + 1, len(items) - 1 - i, f"{v:.0f}", va="center", fontsize=8)
a.set_yticks(range(len(items))); a.set_yticklabels([i[0] for i in items][::-1], fontsize=7); a.set_xlabel("C:N (g/g)"); a.set_title("(a) organic-soil C:N: measured Toolik (blue) vs model (red/orange)"); a.set_xlim(0, 125)
b = ax[1]; x = np.arange(7); w = .27
lit = [R["realised"]["F1"][p]["litCN"] for p in PFT]; lit6 = [R["realised"]["B6"][p]["litCN"] for p in PFT]; par = [R["param"][p]["leaf"]["c2neven"] for p in PFT]
b.bar(x - w, par, w, color="0.7", label="leaf c2neven (param, cnevenbl; B6 copy)"); b.bar(x, lit, w, color="C3", label="realised litterfall C:N, F1 (sp150-199)"); b.bar(x + w, lit6, w, color="C1", label="realised litterfall C:N, B6 (moss on)")
b.axhline(41.3, color="k", ls="--", lw=1, label="lcclnc 41.3 (CMT06 reference litter C:N)")
b.axhline(500 / 12, color="C0", ls=":", lw=1.8, label="Toolik MAT litter pool 500 gC / 12 gN = 41.7 (Shaver Fig 5.6)")
b.set_xticks(x); b.set_xticklabels(PFT, fontsize=8); b.set_yscale("log"); b.set_ylim(20, 1500); b.set_yticks([20, 30, 50, 100, 200, 500, 1000]); b.set_yticklabels(["20", "30", "50", "100", "200", "500", "1000"]); b.set_ylabel("C:N (log)"); b.set_title("(b) litterfall C:N by PFT = tissue C:N (resorption 0 for leaves)"); b.legend(fontsize=6.5, loc="upper left")
fig.suptitle("§67 CNCHECK (1): organic-soil and litter C:N, measured (public sources) vs model; 0 core-h", fontsize=11); fig.tight_layout(); fig.savefig("/tmp/g67/hg_t2_fig126_cncheck_cn.png", dpi=130)
# ---------------- figure 127: regime jumps
fig, ax = plt.subplots(2, 2, figsize=(14, 8.4)); col = {"B5": "C0", "B6": "C1", "B7": "C2", "B8": "C3"}
a = ax[0, 0]
for k in col:
    a.plot(Z[f"{k}_AVLN"], color=col[k], lw=1, label=f"{k} AVLN total"); a.plot(C[k]["deep"], color=col[k], lw=1, ls=":")
    ev = [e for e in C[k]["events"] if e > 100]; 
    if ev: a.axvline(ev[0], color=col[k], lw=.6, ls="--")
a.set_title("(a) AVLN total (solid) and deep storage below the deepest raw-C layer (dotted); dashed = first 14->15 layer switch"); a.set_xlabel("eq year"); a.set_ylabel("g N m-2"); a.legend(fontsize=7); a.title.set_fontsize(8)
a = ax[0, 1]
for k in col:
    D = np.array(C[k]["DEEPC"]); S = np.array(C[k]["SHLWC"]); nl = np.array(C[k]["nl"]); a.plot(D / S, color=col[k], lw=1, label=k)
    sw = [y for y in range(100, 1000) if nl[y] == 15]; a.plot(sw, (D / S)[sw], ".", color=col[k], ms=2)
a.axhspan(2.19, 2.31, color="k", alpha=.12, label="switch band D/S 2.19-2.31"); a.set_title("(b) DEEPC/SHLWC (deep/shallow organic C) vs year; dots = years with 15 layers"); a.set_xlabel("eq year"); a.set_ylabel("DEEPC / SHLWC"); a.legend(fontsize=7); a.title.set_fontsize(9)
a = ax[1, 0]; y0, y1 = 540, 660; yy = np.arange(y0, y1)
a.plot(yy, Z["B6_GPP"][y0:y1], "C1", label="GPP (g C m-2 yr-1)"); a.set_ylabel("GPP"); a2 = a.twinx(); a2.plot(yy, Z["B6_AVLN"][y0:y1], "C0", label="AVLN total"); a2.plot(yy, Z["B6_NIMMOB"][y0:y1], "C2", label="NIMMOB"); a2.set_ylabel("g N m-2 (yr-1)")
nl = np.array(C["B6"]["nl"]); 
for y in range(y0, y1):
    if nl[y] == 15: a.axvspan(y - .5, y + .5, color="gray", alpha=.25, lw=0)
a.set_title("(c) B6 around the switch (grey = year-end structure with 15 layers)"); a.set_xlabel("eq year"); h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper left", bbox_to_anchor=(0.01, 0.62))
a = ax[1, 1]
lab = ["GPP", "NPP", "AVLN", "NIMMOB", "uptake\nsedge", "uptake\ngrass", "uptake\nforb", "uptake\nmoss(3)"]
B = {"B5": (231, 266, 276, 316), "B6": (546, 581, 596, 636), "B7": (680, 713, 726, 766)}
for i, (k, (a0, a1, b0, b1)) in enumerate(B.items()):
    up = lambda s, e, j: np.nanmean(Z[f"{k}_UP"][s:e, j]) if np.isscalar(j) else np.nanmean(Z[f"{k}_UP"][s:e][:, j].sum(1))
    bf = [np.nanmean(Z[f"{k}_GPP"][a0:a1]), np.nanmean(Z[f"{k}_NPP"][a0:a1]), np.nanmean(Z[f"{k}_AVLN"][a0:a1]), np.nanmean(Z[f"{k}_NIMMOB"][a0:a1]), up(a0, a1, 1), up(a0, a1, 2), up(a0, a1, 3), up(a0, a1, [4, 5, 6])]
    af = [np.nanmean(Z[f"{k}_GPP"][b0:b1]), np.nanmean(Z[f"{k}_NPP"][b0:b1]), np.nanmean(Z[f"{k}_AVLN"][b0:b1]), np.nanmean(Z[f"{k}_NIMMOB"][b0:b1]), up(b0, b1, 1), up(b0, b1, 2), up(b0, b1, 3), up(b0, b1, [4, 5, 6])]
    a.bar(np.arange(8) + (i - 1) * .27, (np.array(af) / np.array(bf) - 1) * 100, .27, color=col[k], label=k)
a.axhline(0, color="k", lw=.6); a.set_xticks(range(8)); a.set_xticklabels(lab, fontsize=8); a.set_ylabel("change across the switch (%)"); a.set_title("(d) 14 -> 15 layer switch: change in 35-40-yr means (after/before - 1)"); a.legend(fontsize=7)
fig.suptitle("§67 CNCHECK (2): the late 'regime jumps' of the moss-on eq builds are a layer-count switch (deep humic horizon 1 -> 2 sublayers); existing output only", fontsize=11); fig.tight_layout(); fig.savefig("/tmp/g67/hg_t2_fig127_cncheck_jumps.png", dpi=130)
