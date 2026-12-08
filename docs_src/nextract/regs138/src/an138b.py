# §138b: fig 235 from regr138/an138a.json. usage: an138b.py OUT.png
import sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
d = json.load(open(Path.home() / "tem-dev/hg_t2/regr138/an138a.json")); R, F = d["series"]["RI"], d["series"]["REF"]; y = np.arange(1, 601)
def sm(x, n=10): x = np.asarray(x); z = np.convolve(x, np.ones(n) / n, "valid"); return np.arange(len(z)) + (n + 1) / 2, z
pct = lambda v: (np.array(R[v]) / np.array(F[v]) - 1) * 100
fig, ax = plt.subplots(2, 2, figsize=(14, 9)); fig.suptitle("Fig 235 - item 5 continued (§138): RI vs REF to year 600 (y301-600 new paired continuation from the year-300 restarts, binR110)", fontsize=11)
for a in ax.flat: a.axvline(300.5, color="k", lw=0.8); a.axvspan(501, 600, color="#eee", zorder=0); a.set_xlabel("model year"); a.grid(alpha=0.3)
a = ax[0, 0]
for v, c in (("NPP", "#2a8a2a"), ("GPP", "#3a6fb5")):
    x, z = sm(pct(v)); a.plot(x, z, color=c, lw=1.6, label="%s, 10-yr mean (y501-600 %+.1f%%)" % (v, (np.mean(R[v][500:]) / np.mean(F[v][500:]) - 1) * 100))
a.axhline(10, color="r", ls="--", lw=0.8); a.axhline(-10, color="r", ls="--", lw=0.8, label="G3 ±10%"); a.set_ylim(-15, 20); a.set_ylabel("RI / REF - 1, %"); a.set_title("(a) G3: NPP and GPP", fontsize=9); a.legend(fontsize=8)
a = ax[0, 1]; dA = (np.array(R["ALD"]) - np.array(F["ALD"])) * 100; dT = np.array(R["T5"]) - np.array(F["T5"])
x, z = sm(dA); a.plot(x, z, color="#8a5ab5", lw=1.6, label="ALD RI - REF, cm, 10-yr (y501-600 %+.1f)" % dA[500:].mean()); a.set_ylim(-8, 8); a.set_ylabel("ALD difference, cm")
b = a.twinx(); x, z = sm(dT); b.plot(x, z, color="#d08a00", lw=1.6, label="T5 JJA RI - REF, K, 10-yr (y501-600 %+.3f)" % dT[500:].mean()); b.set_ylim(-0.4, 0.4); b.set_ylabel("T5 difference, K")
a.set_title("(b) thermal: ALD and T5 (G4 pass: vegetation day 151, physics day 178)", fontsize=9); a.legend(fontsize=8, loc="upper left"); b.legend(fontsize=8, loc="lower right")
a = ax[1, 0]; r = pct("SOC_L46"); i5 = int(np.where(r <= -5)[0][0]) + 1
a.plot(y, r, color="#b53a3a", lw=1.8, label="deep SOC L4-L6 (y300 %+.2f%%, y600 %+.2f%%; first ≤ -5%% in y%d)" % (r[299], r[-1], i5))
a.plot(y, pct("MINEC"), color="#3a6fb5", lw=1.2, label="MINEC (y600 %+.2f%%)" % pct("MINEC")[-1]); a.plot(y, pct("SOC_L13"), color="#555", lw=1.2, label="organic C L1-L3 (y501-600 %+.2f%%)" % ((np.mean(R["SOC_L13"][500:]) / np.mean(F["SOC_L13"][500:]) - 1) * 100))
a.axhline(-5, color="r", ls="--", lw=0.8, label="added gate -5%"); a.set_ylabel("RI / REF - 1, %"); a.set_ylim(-10, 2); a.legend(fontsize=7, loc="lower left")
b = a.twinx(); b.plot(y, np.array(R["SOC_L46"]) / 1000, color="#b53a3a", ls=":", lw=1); b.plot(y, np.array(F["SOC_L46"]) / 1000, color="k", ls=":", lw=1); b.set_ylabel("L4-L6 SOC, kg C m-2 (dotted: red RI, black REF)")
a.set_title("(c) deep SOC gap keeps widening (REF accumulates +222-285 g/100 yr, RI +41-64)", fontsize=9)
a = ax[1, 1]
for v, c, l in (("ORGN_L13", "#555", "organic-horizon ORGN L1-L3"), ("ORGN_L46", "#b53a3a", "ORGN L4-L6"), ("ORGN_tot", "#2a8a2a", "ORGN total")):
    a.plot(y, pct(v), color=c, lw=1.6, label="%s (y501-600 %+.1f%%)" % (l, (np.mean(R[v][500:]) / np.mean(F[v][500:]) - 1) * 100))
a.axhline(14.7, color="#555", ls="--", lw=0.8, label="+14.7%: organic N accepted for gate 3 (§99)"); a.set_ylabel("RI / REF - 1, %"); a.set_ylim(0, 90); a.legend(fontsize=7)
a.set_title("(d) organic N by layer: L4-L6 levels at +66%, L1-L3 still relaxing", fontsize=9)
plt.tight_layout(rect=(0, 0, 1, 0.96)); plt.savefig(sys.argv[1], dpi=110)
