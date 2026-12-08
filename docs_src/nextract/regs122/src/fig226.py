import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path.home(); D = H / "tem-dev/nextract/wt/docs_src/nextract/regs122/data/"; R = json.load(open(D / "series122.json")); y = np.arange(1, 301)
fig, ax = plt.subplots(2, 2, figsize=(13, 8.6)); fig.suptitle("§122  TVC S22 Warming_nfeed (CMT51): organic re-init (target 55) only, 300 sc years from the S22 spinP2 restart (binR117; d2m off, deep_carbon off)", fontsize=10)
a = ax[0, 0]; cols = ["tab:blue", "tab:orange", "tab:green"]
for i, (c, l) in enumerate(zip(cols, ("L1", "L2", "L3"))):
    a.plot(y, R["REF"]["L"][i], "-", color=c, lw=1, alpha=0.6); a.plot(y, R["OI"]["L"][i], "--", color=c, lw=1.8, label="%s (solid REF, dashed OI)" % l)
a.plot(y, R["REF"]["bulk"], "k-", lw=1, label="bulk organic REF"); a.plot(y, R["OI"]["bulk"], "k--", lw=1.8, label="bulk organic OI")
a.axhspan(36, 79, color="k", alpha=0.07); a.axhline(55, color="tab:red", ls=":", lw=1); a.set_yscale("log"); a.set_xlabel("year of the continuation"); a.set_ylabel("organic C:N"); a.legend(fontsize=7, loc="upper right"); a.set_title("(a) C:N after the reset: L1-L3 62.9/53.9/54.5 -> 73.4/64.4/65.0 (band 36-79 shaded)", fontsize=8)
a = ax[0, 1]; dn = np.array(R["OI"]["nlost"]) - np.array(R["REF"]["nlost"])
a.plot(y, R["REF"]["nlost"], color="0.4", label="NLOST REF"); a.plot(y, R["OI"]["nlost"], color="tab:red", label="NLOST OI"); a.set_ylabel("N lost, g/m2/yr"); a.set_xlabel("year"); a2 = a.twinx(); a2.plot(y, np.cumsum(dn), "k:", label="cumulative extra loss (right)"); a2.set_ylabel("cumulative OI-REF, g N/m2")
h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.set_ylim(0.03, 0.23); a.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper center", ncol=3); a.set_title("(b) G2 fails: DIN +46% (y51-150), +42% (y201-300); limit 2%", fontsize=8)
a = ax[1, 0]; add = [9.52, 28.40, 71.23]; a.bar(["added L1", "added L2", "added L3"], add, color=cols); a.bar(["total added", "kept in\norg. N (y300)", "extra NLOST\n(300 yr)", "extra AVLN\n(y300)"], [109.15, 98.7, 9.67, 0.62], color=["k", "tab:green", "tab:red", "tab:blue"])
for i, v in enumerate(add + [109.15, 98.7, 9.67, 0.62]): a.text(i, v + 1.5, "%.1f" % v, ha="center", fontsize=8)
a.tick_params(axis="x", labelsize=6.5); a.set_ylabel("g N/m2"); a.set_title("(c) re-init added 109.15 g N (organic horizon N 483 -> 592); 90% still in organic N at year 300", fontsize=8)
a = ax[1, 1]; a.axis("off")
T = ["Carry rule, OI vs REF (y51-150 | y201-300):",
     " (a) uptake      +0.87% | -0.11%   neutral",
     " (b) organic C:N 32.9->27.0 | 33.3->27.5  improved (x0.82|x0.83)",
     " (c) organic AVLN 3.07->6.69 | 2.97->6.20 ug/g improved (x2.18|x2.08)",
     "     improved 2, worsened 0  -> criteria met",
     " G1 pass | G2 DIN 0.0722->0.1058 (+46%) | 0.0716->0.1015 (+42%) FAIL",
     " G3 NPP 104.62=104.62 pass | G4 pass | G5 pass",
     " NPP +0.0% | deep L4-L6 SOC -0.0%  pass",
     "=> NOT CARRIED (G2).",
     "Tests the re-init lever only, not the full RI.",
     "K0 switches-off vs existing S22 output: 0 of 730 differ.",
     "Chain S150+E150 == single 300 (restart bit-identical)."]
a.text(0, 1, "\n".join(T), va="top", fontsize=8.4, family="monospace")
plt.tight_layout(rect=(0, 0, 1, 0.95)); plt.savefig(H / "tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig226_tvc_orgreinit.png", dpi=130); print("ok")
