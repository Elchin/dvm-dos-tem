# §135b: fig 233 from regr135/an135a.json (existing output only). usage: an135b.py OUT.png
import sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = json.load(open(str(__import__("pathlib").Path.home() / "tem-dev/hg_t2/regr135/an135a.json")))
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; T = [d["targets"][p] for p in PFT]
fig, ax = plt.subplots(2, 2, figsize=(14, 9.2)); fig.suptitle("Fig 233 - item 4 (uptake real and accounted for), Toolik CMT06, RI and REF years 201-300 (existing output only)", fontsize=11)
a = ax[0, 0]; x = np.arange(7); w = 0.27
for j, (arm, c) in enumerate((("RI", "#3a6fb5"), ("REF", "#b53a3a"))):
    o = d[arm]["y201-300"]; mi = [o["up_pft"][p] - o["org_pft"][p] for p in PFT]; og = [o["org_pft"][p] for p in PFT]
    a.bar(x + (j - 0.5) * w, mi, w, color=c, alpha=0.45, label=arm + " mineral"); a.bar(x + (j - 0.5) * w, og, w, bottom=mi, color=c, label=arm + " organic (NUPTAKEORG)")
a.bar(x + 0.5 * w + 0.27, T, w, color="#444", label="CMT06 target (pyddt)"); a.set_xticks(x + 0.14); a.set_xticklabels(PFT); a.set_ylabel("g N m-2 yr-1")
ri = d["RI"]["y201-300"]; a.set_title("(a) uptake by PFT: total %.2f vs target %.2f; graminoid organic share %.2f" % (ri["STLAB"], d["target_sum"], ri["graminoid_org_share"]), fontsize=9); a.legend(fontsize=7)
a = ax[0, 1]; ys = np.arange(1, 301)
for arm, c in (("RI", "#3a6fb5"), ("REF", "#b53a3a"), ("R133C", "#2a8a2a"), ("R133P", "#d08a00")):
    s = d[arm]["series"]; r = np.abs(np.array([np.nan if (v is None) else u - v for u, v in zip(s["UPMIN"], s["UPMIN_impl"])], float)); r = np.maximum(r, 1e-9)
    a.semilogy(ys, r, color=c, lw=0.8, label={"R133P": "§133 P (n_avln_pool 1 + n_sink_budget 2)", "R133C": "§133 control", "RI": "RI", "REF": "REF"}[arm])
a.set_xlabel("model year of chain (§133 arms: extension year)"); a.set_ylabel("|reported mineral uptake - implied by AVLN budget|, g N m-2 yr-1"); a.set_title("(b) ledger: NUPTAKE (ST+LAB-ORG) vs NINPUT+net_post-DIN-dAVLN", fontsize=9); a.legend(fontsize=7); a.grid(alpha=0.3, which="both")
a = ax[1, 0]; lab = ["NINPUT (BNF)", "DIN loss", "DON loss", "gain (kept)", "gross min", "immobilisation", "net min (post)", "mineral uptake", "organic uptake", "litter N return", "dVEGN"]
v = [ri["NINPUT"], ri["DIN"], ri["DON"], ri["gain"], ri["gross_eff"], ri["immob_eff"], ri["net_post"], ri["UPMIN"], ri["ORG"], ri["Lveg"], ri["dVEGN"]]
cols = ["#555"] * 4 + ["#7a9"] * 3 + ["#d08a00", "#2a8a2a", "#8a5ab5", "#aaa"]; a.barh(lab[::-1], v[::-1], color=cols[::-1]); [a.text(max(val, 0) + 0.03, i, "%.3f" % val, va="center", fontsize=7) for i, val in enumerate(v[::-1])]
a.set_xlabel("g N m-2 yr-1, RI y201-300"); a.set_title("(c) column budget: organic uptake %.2f of %.2f total; litter return %.3f = uptake %.3f - dVEGN" % (ri["ORG"], ri["STLAB"], ri["Lveg"], ri["STLAB"]), fontsize=9)
a = ax[1, 1]; k = ["y1-10", "y91-100", "y101-200", "y201-300", "y291-300"]; xx = np.arange(len(k)); w = 0.2
for j, (arm, c) in enumerate((("RI", "#3a6fb5"), ("REF", "#b53a3a"), ("R133C", "#2a8a2a"), ("R133P", "#d08a00"))):
    a.bar(xx + (j - 1.5) * w, [d[arm][q]["org_share"] for q in k], w, color=c, label=arm)
a.axhspan(0.70, 0.95, color="#ccc", alpha=0.4, label="70-95% sanity gate (graminoid; §53-§60)"); a.set_ylim(0.8, 1.0); a.set_xticks(xx); a.set_xticklabels(k); a.set_ylabel("organic share of plant N (all PFTs; graminoid is 0.98-0.99)"); a.set_title("(d) organic share of ST+LAB, by window", fontsize=9); a.legend(fontsize=7, loc="lower right")
plt.tight_layout(rect=(0, 0, 1, 0.96)); plt.savefig(sys.argv[1], dpi=110)
