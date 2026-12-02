"""§102 figures (box, from regs102 JSON): fig203 B2a arms vs REF; fig204 restart-chain energy diagnostic."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
D = Path(__file__).parent / "data"; O = Path(__file__).parent / "figs"; O.mkdir(exist_ok=True)
F = json.load(open(D / "dataN102_fig203.json")); E = json.load(open(D / "dataN102_chain_energy.json"))
rm = lambda x, n=10: np.convolve(x, np.ones(n) / n, "valid")
col = dict(A21="tab:orange", A21L78="tab:blue", A246="tab:red")
lab = dict(A21="§101 A21 (L4–L8, +514 g N... C:N 21)", A21L78="§102 A21L78 (L7–L8, +181 g N, C:N 21)", A246="§102 A246 (L4–L8, +655 g N, C:N 24.6)")
lab["A21"] = "§101 A21 (active, C:N 21)"
fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
r = np.array(F["REF"]["NPP"]); y = np.arange(1, len(r) + 1)
a = ax[0, 0]
for k in ("A21", "A21L78", "A246"):
    x = np.array(F[k]["NPP"]); a.plot(y[9:], rm(x / r), color=col[k], label=lab[k])
a.axhspan(0.9, 1.1, color="0.9", zorder=0, label="±10 % (G3)"); a.axhline(1, color="k", lw=.6); a.axvspan(201, 300, color="tab:green", alpha=.06, label="score window 201–300")
a.set(title="NPP pulse: 10-yr running mean NPP / REF", xlabel="year", ylabel="ratio"); a.legend(fontsize=8)
a = ax[0, 1]
a.plot(y, F["REF"]["AVLN_actmin"], "k", lw=1, label="REF")
for k in ("A21", "A21L78", "A246"): a.plot(y, F[k]["AVLN_actmin"], color=col[k], lw=1, label=k)
a.set(title="Stranding: active-mineral AVLN (layer top < 0.75 m)", xlabel="year", ylabel="g N m$^{-2}$"); a.legend(fontsize=8)
a = ax[1, 0]
for k, ls in (("A21L78", "-"), ("A246", "-")):
    for i in ("7", "8") if k == "A21L78" else ("4", "6", "8"):
        a.plot(y, F[k]["CN"][i], color=col[k], ls={"4": "-", "6": "--", "7": "-", "8": ":"}[i], lw=1, label=f"{k} L{i}")
a.set(title="C:N drift in the fertilised layers", xlabel="year", ylabel="C:N", ylim=(0, 60)); a.legend(fontsize=8, ncol=2)
a = ax[1, 1]; a.axis("off")
txt = ("§8 score vs §101 REF (yrs 201–300, G2 DIN tolerance 2 %)\n\n"
       "A21L78: +181.1 g N, 99.7 % retained at yr 300\n"
       "  NPP −0.3 %, GPP −0.1 %, DIN +0.06 %; metrics a,b neutral, c worse\n"
       "  active-mineral AVLN ×2.33 (stranding flag), C:N L7/L8 21.0→20.7\n"
       "  gates fail: G5 band, G5 mineral ≤2× → NOT carried\n\n"
       "A246: +655.2 g N, 95.7 % retained at yr 300\n"
       "  NPP +9.8 %, GPP +10.2 %, DIN +5.5 %; metrics a,b,c improved\n"
       "  NPP pulse max ×1.49 (yr 259), settles yr 293; AVLN act-min ×1.89\n"
       "  C:N L4–L7 rise 24.6→40–44 (drift flag), 2 integrator safety-net events\n"
       "  gates fail: G2 DIN (+5.5 % > 2 %), G3 GPP (+10.2 %) → NOT carried")
a.text(0, 1, txt, va="top", family="monospace", fontsize=8.5)
fig.suptitle("hg_t2 §102 — B2a arms (binR102, continuous from gate-3 copy) vs §101 continuous REF"); fig.tight_layout()
fig.savefig(O / "hg_t2_fig203_s102_b2a_arms.png", dpi=110); plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
a = ax[0]
for k, c, l in (("D", "tab:gray", "§101 D chain (no F1/F2)"), ("F", "tab:purple", "§102 F chain (F1+F2 on)")):
    a.plot(E[k]["dh1"], color=c, label=l)
a.axhline(0, color="k", lw=.6); a.set(title="restart minus continuous: end-of-day column enthalpy (yr 3)", xlabel="day of year", ylabel="ΔH (J m$^{-2}$)"); a.legend(fontsize=8)
a = ax[1]; terms = ["init", "bsnow", "rsnow", "unattr"]
cont = [0, -6942578.268, 488392.8924, 0]; rstF = [0, 0, 0, -6942578.268]; rstD = [147.35, 0, 0, 0]
xx = np.arange(4); w = .27
sl = lambda v: np.sign(v) * np.log10(1 + np.abs(v))
a.bar(xx - w, sl(np.array(cont)), w, label="continuous", color="k"); a.bar(xx, sl(np.array(rstD)), w, label="§101 restart", color="tab:gray"); a.bar(xx + w, sl(np.array(rstF)), w, label="§102 restart (F1)", color="tab:purple")
a.set_xticks(xx, terms); a.set(title="day 0 (Jan 1) energy bookkeeping, sign·log10(1+|J|)", ylabel="signed log10 J"); a.legend(fontsize=8)
fig.suptitle("§102 item 1 — F1 removes the restart re-projection (init 147 J → 0)\nbut the Jan-1 snow-layer remap is still lost after restart (rsnow 488 kJ missing; bsnow booked as unattr)")
fig.tight_layout(); fig.savefig(O / "hg_t2_fig204_s102_restart_chain.png", dpi=110)
