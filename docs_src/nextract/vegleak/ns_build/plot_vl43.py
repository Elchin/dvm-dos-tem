#!/usr/bin/env python3
"""Section 43 figures: fig87 K3P2 monthly N residual (total / veg step / soil step) with veg give-up months;
fig88 the leak month (year 197 Oct) budget components vs the same month a year earlier."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/vegleak/"; F = "/workspace/hg/nloss/figs/"
def load(f):
    a = np.loadtxt(D + f, usecols=range(1, 23)); c = "yr m gu sgu V0 V1 V2 S0 S1 up1 up2 litn nex nexo norg bnfd ain oin al ol sd vd".split()
    d = dict(zip(c, a.T)); d["tot"] = (d["V2"] + d["S1"]) - (d["V0"] + d["S0"]) - (d["ain"] + d["oin"] - d["al"] - d["ol"])
    d["rv"] = (d["V2"] - d["V0"]) - (d["up2"] - d["litn"]); d["rs"] = (d["S1"] - d["S0"]) - (d["litn"] + d["ain"] + d["oin"] - d["al"] - d["ol"] - d["nex"] - d["nexo"])
    d["t"] = d["yr"] + 1 + d["m"] / 12.0; return d
b, f = load("nsb_VL_K3P2d.txt"), load("nsb_VL_K3P2f.txt")
fig, ax = plt.subplots(1, 2, figsize=(15, 5), gridspec_kw={"width_ratios": [2, 1]})
ax[0].plot(b["t"], b["tot"], lw=0.8, label="total (veg+soil) residual, pre-fix binary (diag only)")
ax[0].plot(f["t"], f["tot"], "--", lw=0.8, label="with the tested litter-placement change (identical)")
ax[0].plot(b["t"], b["rv"], lw=0.8, label="vegetation step residual")
g = b["gu"] > 0; ax[0].scatter(b["t"][g], b["tot"][g], color="r", zorder=5, s=30, label=f"veg give-up months ({g.sum()}), |res| <= {np.abs(b['tot'][g]).max():.0e}")
k = np.argmax(np.abs(b["tot"])); ax[0].annotate(f"year {int(b['yr'][k])+1} month {int(b['m'][k])+1}: {b['tot'][k]:.4f} g N\nsoil step, no give-up, no uptake", (b["t"][k], b["tot"][k]), xytext=(118, -0.035), arrowprops=dict(arrowstyle="->"))
ax[0].set_xlabel("spin-up year (monthly)"); ax[0].set_ylabel("monthly N residual g N m$^{-2}$"); ax[0].set_title("K3P2 (Toolik-prod, mode 3 + NORG): monthly N budget"); ax[0].legend(fontsize=7.5, loc="lower left")
ins = ax[0].inset_axes([0.08, 0.30, 0.45, 0.35]); m = np.abs(b["tot"]) < 1e-3
ins.plot(b["t"][m], b["tot"][m], lw=0.4); ins.set_title("all other months (|res| < 1e-3)", fontsize=7); ins.tick_params(labelsize=6)
sel = lambda d, y, mo: int(np.where((d["yr"] == y) & (d["m"] == mo))[0][0])
names = ["litterfall N\n(veg→soil)", "ΔS soil", "uptake", "deposition\n+inputs", "losses", "residual"]
for i, (y, lab) in enumerate([(195, "year 196 Oct"), (196, "year 197 Oct (leak)")]):
    j = sel(b, y, 9); v = [b["litn"][j], b["S1"][j] - b["S0"][j], b["up2"][j], b["ain"][j] + b["oin"][j], b["al"][j] + b["ol"][j], b["tot"][j]]
    ax[1].bar(np.arange(6) + (i - 0.5) * 0.38, v, 0.38, label=lab)
ax[1].axhline(0, color="k", lw=0.5); ax[1].set_xticks(range(6)); ax[1].set_xticklabels(names, fontsize=8); ax[1].set_ylabel("g N m$^{-2}$ month$^{-1}$")
ax[1].set_title("Leak month: the soil keeps only 1/3 of the litter N"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(F + "hg_t2_fig87_vegleak_monthly_budget.png", dpi=130); plt.close(fig)
print("give-up months", [(int(b["yr"][i]) + 1, int(b["m"][i]) + 1, round(b["tot"][i], 6)) for i in np.where(g)[0]])
print("max|res| excluding leak month", np.sort(np.abs(b["tot"]))[-2], "max|rv|", np.abs(b["rv"]).max(), "leak", b["tot"][k], "f leak", f["tot"][k])
print("identical f vs b", np.array_equal(b["tot"], f["tot"]))
