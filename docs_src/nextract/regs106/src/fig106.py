"""§106 fig209: 50+50 restart chain vs 100-yr continuous L — bitwise; growingttime queues at hand-over and end."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path(__file__).parent; D = json.load(open(H / "data/dataN106_5050.json")); O = H / "figs"; O.mkdir(exist_ok=True)
R = D["restart"]; q = {k: np.array(R[k]["growingttimeA"])[0, 0, :, 0] for k in R}
fig, ax = plt.subplots(1, 2, figsize=(12.4, 4.8))
a = ax[0]
labs = ["A yrs 1–50\nvs L yrs 1–50\n(53 nc vars, restart skipped)", "B yrs 51–100\nvs L yrs 51–100\n(123 vars incl. restart)", "energy_daily\nA vs L head\n(31 cols × 18250 d)", "energy_daily\nB vs L tail\n(31 cols × 18250 d)"]
n = [53, 123, 31, 31]; dif = [0, 0, len(D["energy_A_vs_Lhead"]["differ"]), len(D["energy_B_vs_Ltail"]["differ"])]
a.bar(range(4), n, color="tab:green", label="identical"); a.bar(range(4), dif, bottom=[x - y for x, y in zip(n, dif)], color="tab:red", label="different")
for i, (x, y) in enumerate(zip(n, dif)): a.text(i, x + 2, f"{y} differ", ha="center", fontsize=9)
a.set(xticks=range(4), ylabel="variables / columns compared", title="50+50 vs 100-yr continuous L: every comparison bitwise", ylim=(0, 140))
a.set_xticklabels(labs, fontsize=7.5); a.legend(fontsize=8, loc="upper left")
a = ax[1]; i = np.arange(10)
a.plot(i, q["A50"], "x:", color="tab:gray", label="A restart, end yr 50 (hand-over)")
a.plot(i, q["L100"], "o-", color="tab:green", lw=2.5, label="continuous L, end yr 100")
a.plot(i, q["B50"], "s--", color="tab:blue", lw=1.2, label="B (F1–F5), end yr 100 = L")
a.set(xticks=i, xlabel="growingttimeA queue index (0 = newest)", ylabel="degree-days", title="growingttime queue (restart-eq.nc, PFT 0)")
lo = min(q["A50"].min(), q["L100"].min()); a.set_ylim(lo - 30, max(q["A50"].max(), q["L100"].max()) + 10)
a.text(0.02, 0.02, "Hand-over (B log): rtfrozendays 111; rtdpgdd seed 254.548 → 0 (F5);\nprvltrfcnque 12 entries per layer (F4). growingttime: A end 254.548,\nB end = L end = 275.669.", transform=a.transAxes, fontsize=7.5, va="bottom", bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
a.legend(fontsize=8, loc="upper right")
fig.suptitle("§106: A 50 yr (F1–F3) → B 50 yr (F1–F5, binR105) is bitwise vs continuous L 100 yr (F1–F3) from CK", fontsize=11)
fig.tight_layout(); p = O / "hg_t2_fig209_s106_5050_chain.png"; assert not p.exists(); fig.savefig(p, dpi=130); print(p)
