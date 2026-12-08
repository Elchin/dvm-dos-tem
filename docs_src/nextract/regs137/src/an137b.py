# §137b: fig 234 from regr137/an137a.json. usage: an137b.py OUT.png
import sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
d = json.load(open(Path.home() / "tem-dev/hg_t2/regr137/an137a.json")); R, F = d["series"]["RI"], d["series"]["REF"]; y = np.arange(1, 301)
def sm(x, n=10): x = np.asarray(x); z = np.convolve(x, np.ones(n) / n, "valid"); return np.arange(len(z)) + (n + 1) / 2, z
pct = lambda v: (np.array(R[v]) / np.array(F[v]) - 1) * 100
fig, ax = plt.subplots(2, 2, figsize=(14, 9)); fig.suptitle("Fig 234 - item 5 (C and thermal side), RI vs REF at Toolik CMT06, 300 yr; settled window y201-300 shaded (existing output only)", fontsize=11)
for a in ax.flat: a.axvspan(201, 300, color="#eee", zorder=0); a.set_xlabel("model year"); a.grid(alpha=0.3)
a = ax[0, 0]
for v, c in (("NPP", "#2a8a2a"), ("GPP", "#3a6fb5")):
    a.plot(y, pct(v), color=c, lw=0.4, alpha=0.4); x, z = sm(pct(v)); a.plot(x, z, color=c, lw=2, label="%s (y201-300 %+.1f%%)" % (v, (np.mean(R[v][200:]) / np.mean(F[v][200:]) - 1) * 100))
a.axhline(10, color="r", ls="--", lw=0.8); a.axhline(-10, color="r", ls="--", lw=0.8, label="G3 ±10%"); a.set_ylabel("RI / REF - 1, %"); a.set_ylim(-15, 20); a.set_title("(a) G3: NPP and GPP", fontsize=9); a.legend(fontsize=8)
a = ax[0, 1]; dA = (np.array(R["ALD"]) - np.array(F["ALD"])) * 100; dT = np.array(R["T5"]) - np.array(F["T5"])
a.plot(y, dA, color="#8a5ab5", lw=0.4, alpha=0.4); x, z = sm(dA); a.plot(x, z, color="#8a5ab5", lw=2, label="ALD RI - REF, cm (y201-300 %+.1f)" % dA[200:].mean()); a.set_ylabel("ALD difference, cm")
b = a.twinx(); b.plot(y, dT, color="#d08a00", lw=0.4, alpha=0.4); x, z = sm(dT); b.plot(x, z, color="#d08a00", lw=2, label="T5 JJA RI - REF, K (y201-300 %+.3f)" % dT[200:].mean()); b.set_ylabel("T5 difference, K"); b.set_ylim(-0.6, 0.6); a.set_ylim(-12, 12)
g = d["G4"]; a.set_title("(b) thermal: ALD and T5 (G4: vegetation first differs day %d, physics day %d)" % (g["veg_first_day"], g["phys_first_day"]), fontsize=9); a.legend(fontsize=8, loc="upper left"); b.legend(fontsize=8, loc="lower right")
a = ax[1, 0]
for v, c, l in (("SOC_L13", "#555", "organic C L1-L3"), ("SOC_L46", "#b53a3a", "deep SOC L4-L6"), ("MINEC", "#3a6fb5", "MINEC")):
    a.plot(y, pct(v), color=c, lw=1.6, label="%s (y201-300 %+.2f%%, y300 %+.2f%%)" % (l, (np.mean(R[v][200:]) / np.mean(F[v][200:]) - 1) * 100, pct(v)[-1]))
s = d["settle"]["SOC_L46"]; t = np.arange(201, 361); p = np.polyfit(np.arange(200, 300), pct("SOC_L46")[200:], 1); a.plot(t, np.polyval(p, t - 1), "r:", lw=1.2, label="L4-L6 linear trend y201-300 (%.2f%%/100 yr), extended" % s["slope_rel_pct_per100"])
a.axhline(-5, color="r", ls="--", lw=0.8); a.axhline(5, color="r", ls="--", lw=0.8); a.set_xlim(0, 360); a.set_ylabel("RI / REF - 1, %"); a.set_title("(c) soil C: organic horizon, deep L4-L6 (±5% gate), mineral", fontsize=9); a.legend(fontsize=7, loc="lower left")
a = ax[1, 1]
for v, c, l in (("ORGN_L13", "#555", "organic ORGN L1-L3"), ("ORGN_L46", "#b53a3a", "ORGN L4-L6"), ("ORGN_tot", "#2a8a2a", "ORGN total")):
    a.plot(y, np.array(R[v]) - np.array(F[v]), color=c, lw=1.6, label="%s (y201-300 %+.1f g, %+.0f%%)" % (l, np.mean(np.array(R[v][200:]) - np.array(F[v][200:])), (np.mean(R[v][200:]) / np.mean(F[v][200:]) - 1) * 100))
a.set_ylabel("RI - REF, g N m-2"); a.set_title("(d) organic N: the re-init N (+86 g at y0) moving from L1-L3 to L4-L6", fontsize=9); a.legend(fontsize=8)
plt.tight_layout(rect=(0, 0, 1, 0.96)); plt.savefig(sys.argv[1], dpi=110)
