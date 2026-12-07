"""S108 fig212: d2m_transfer_cn arm (alpha 0.5, target 25; T1 r=0.3 + gate 3; F1-F3) - layer C:N at yr 300 from restart-eq.nc."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path(__file__).parent; D = json.load(open(H / "data/dataN108_restartCN.json")); O = H / "figs"; O.mkdir(exist_ok=True)
fig, ax = plt.subplots(figsize=(9.5, 4.8)); x = np.arange(1, 8); w = 0.2
for j, (k, lab, c) in enumerate((("CK", "CK start", "tab:gray"), ("G3T", "gate-3 CK ref (y300)", "tab:orange"), ("R03G3", "T1 r=0.3 + g3 (y300)", "tab:green"), ("arm", "arm: + d2m_transfer_cn (y300)", "tab:blue"))):
    ax.bar(x + (j - 1.5) * w, D[k], w, label=lab, color=c)
ax.set(xticks=x, xticklabels=["L1 fib", "L2 fib", "L3 hum", "L4 min", "L5 min", "L6 min", "L7 min"], ylabel="layer C:N (SOM C / orgN)", title="S108: deep-C transfer N at C:N 25 (alpha 0.5) lowers L4-L6 C:N 19-29 %; donor humic L3 rises")
ax.legend(fontsize=8)
ax.text(0.01, 0.97, "arm vs G3T, y201-300: NPP -2.0 %, ALD +1.5 %, soil-N drift 0.006 %/100 yr, organic AVLN 0.030 vs 0.031 g/m2,\nNLOST 0.459 vs 0.513; vs T1 r=0.3: NPP -4.5 %. Off-identity 10 yr and 2+1 (F1-F5 + switch) bitwise.", transform=ax.transAxes, fontsize=7.5, va="top", bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
fig.tight_layout(); p = O / "hg_t2_fig212_s108_d2m_transfer_cn.png"; assert not p.exists(); fig.savefig(p, dpi=120); print(p)
