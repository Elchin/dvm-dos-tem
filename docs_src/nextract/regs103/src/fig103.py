"""§103 figures (box, from regs103 JSON): fig205 B2a L4-L6 (C:N 24.6) vs §102 A246 and REF; fig206 restart chain after F3."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path(__file__).parent; D = H / "data"; O = H / "figs"; O.mkdir(exist_ok=True)
F = json.load(open(D / "dataN103_fig205.json"))
rm = lambda x, n=10: np.convolve(x, np.ones(n) / n, "valid")
col = dict(A246="tab:red", A246L46="tab:green"); lab = dict(A246="§102 A246 (L4–L8, +655 g N)", A246L46="§103 A246L46 (L4–L6, +533 g N)")
fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
r = np.array(F["REF"]["NPP"]); y = np.arange(1, len(r) + 1)
a = ax[0, 0]
for k in ("A246", "A246L46"): a.plot(y[9:], rm(np.array(F[k]["NPP"]) / r), color=col[k], label=lab[k])
a.axhspan(0.9, 1.1, color="0.9", zorder=0, label="±10 % (G3)"); a.axhline(1, color="k", lw=.6); a.axvspan(201, 300, color="tab:blue", alpha=.06, label="score window 201–300")
a.set(title="NPP pulse: 10-yr running mean NPP / REF", xlabel="year", ylabel="ratio"); a.legend(fontsize=8)
a = ax[0, 1]; a.plot(y, F["REF"]["AVLN_actmin"], "k", lw=1, label="REF")
for k in ("A246", "A246L46"): a.plot(y, F[k]["AVLN_actmin"], color=col[k], lw=1, label=k)
a.plot(y, 2 * np.array(F["REF"]["AVLN_actmin"]), "k:", lw=.8, label="2× REF (stranding limit, on window means)")
a.set(title="Stranding: active-mineral AVLN (layer top < 0.75 m)", xlabel="year", ylabel="g N m$^{-2}$"); a.legend(fontsize=8)
a = ax[1, 0]
for k in ("A246", "A246L46"):
    for i, ls in (("4", "-"), ("5", "--"), ("6", ":")): a.plot(y, F[k]["CN"][i], color=col[k], ls=ls, lw=1, label=f"{k} L{i}")
a.set(title="C:N in L4–L6 (spikes = layer-structure shifts)", xlabel="year", ylabel="C:N", ylim=(0, 60)); a.legend(fontsize=8, ncol=2)
a = ax[1, 1]; a.axis("off")
txt = ("§8 vs §101 REF (yrs 201–300, G2 tolerance 2 %)\n\n"
       "A246L46 (§103): +532.5 g N in L4–L6 (b2_maxald 0.5 band limit)\n"
       "  a/b/c improved (+38.6 % / 0.529 / 2.22)\n"
       "  NPP +9.9 %, GPP +10.4 % (G3 GPP FAIL), DIN +5.2 % (G2 FAIL)\n"
       "  pulse: 10-yr max ×1.24 (annual ×1.48, yr 259), settles yr 292\n"
       "  stranding: act-min AVLN ×1.19 (no flag), organic ×1.21\n"
       "  C:N 24.6 → 43.7/43.7/41.3; drift flag L5, L6\n"
       "  N retained 94.8 %; 3 safety-net + 3 give-up rows\n"
       "  → NOT carried\n\n"
       "A246 (§102, L4–L8 +655 g N): NPP +9.8 %, GPP +10.2 %,\n"
       "  DIN +5.5 %, act-min ×1.89 → NOT carried\n"
       "Dropping L7–L8 removes the stranding, not the GPP/DIN fails.")
a.text(0, 1, txt, va="top", family="monospace", fontsize=8.5)
fig.suptitle("hg_t2 §103: B2a C:N 24.6 on L4–L6 (binR103, continuous from a gate-3 copy) vs §101 continuous REF"); fig.tight_layout()
fig.savefig(O / "hg_t2_fig205_s103_b2a_L46.png", dpi=110); plt.close(fig)
E2 = json.load(open(H.parent / "s102/data/dataN102_chain_energy.json")); E3 = json.load(open(D / "dataN103_chain_energy_F3.json")); V3 = json.load(open(D / "dataN103_chain_vars_F3.json"))
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
a = ax[0]
a.plot(E2["D"]["dh1"], color="tab:gray", label="§101 restart (no fixes)"); a.plot(E2["F"]["dh1"], color="tab:purple", label="§102 F1+F2"); a.plot(E3["dh1"], color="tab:green", lw=2, label="§103 F1+F2+F3 (THERMAL2)")
a.axhline(0, color="k", lw=.6); a.axvline(167, color="tab:green", ls=":", lw=.8)
a.set(title="restart minus continuous: end-of-day column enthalpy, yr 3", xlabel="day of year", ylabel="ΔH (J m$^{-2}$)"); a.legend(fontsize=8)
a.text(170, 300, "§103: identical to day 166;\nfirst residual diff day 167,\nH diff from day 183 (≤ 23 J)", fontsize=8, color="tab:green")
a = ax[1]; o = V3["out"]; names = sorted(o, key=lambda k: (o[k]["n"] != 12, o[k]["first"]))
mon = [k for k in names if o[k]["n"] == 12]
a.scatter([o[k]["first"] for k in mon], range(len(mon)), s=120, color=["tab:red" if k.startswith("RHSOM") else "tab:green" for k in mon], zorder=3); a.grid(axis="x", lw=.3)
a.set_yticks(range(len(mon)), [k.split("_")[0] for k in mon]); a.set_xlim(-0.5, 11); a.invert_yaxis()
a.set(title="§103 2+1 chain: first differing month (monthly outputs)", xlabel="month index (0 = Jan)")
a.text(5.6, 2.5, "RHSOM differs from January: soil-BGC memory.\nPrime suspect (code reading, not yet run-tested):\nlitterfall C:N queue restored with <= 1 of 12 entries\n→ N mineralisation → GPP/NPP/VEGC from June", fontsize=8)
fig.suptitle("§103 item 1: F3 makes the thermal/snow hand-over exact for 166 days; the remaining restart difference starts in soil BGC (RHSOM, month 0)")
fig.tight_layout(); fig.savefig(O / "hg_t2_fig206_s103_restart_chain_F3.png", dpi=110)
