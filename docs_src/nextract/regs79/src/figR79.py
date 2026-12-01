import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/"; O = D + "figs/"; L = json.load(open(D + "data79/an79a2.json"))
order = ["AB", "AW", "AC", "AS", "AK", "AD", "AT2", "AT2C", "AT2K", "AL6", "AL6D", "AL", "AO"]
lab = {"AB": "as written", "AW": "moss_water\nback", "AC": "moss_tc\nback", "AS": "snowmelt\nback", "AK": "ksat_harm\nback", "AD": "lowsat\nback", "AT2": "solver+snowm\n+moss_water", "AT2C": "+ moss_tc", "AT2K": "+ ksat+lowsat", "AL6": "all 6\nlegacy", "AL6D": "6 + deep_c", "AL": "all 7 incl.\norg_tc (wrong)", "AO": "org_tc\nalone"}
col = ["tab:blue"] + ["tab:orange"] * 5 + ["tab:green"] * 3 + ["tab:red"] * 2 + ["gray", "gray"]
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
for j, (k, t) in enumerate((("ALD", "ALD (m), sp y21-40"), ("T5_JJA", "JJA T(5 cm) (C), sp y21-40"))):
    ax[j].bar(range(len(order)), [L[n][k] for n in order], color=col); ax[j].set_xticks(range(len(order))); ax[j].set_xticklabels([lab[n] for n in order], fontsize=6.5); ax[j].set_title(t)
ax[0].axhline(0.794, c="k", ls="--"); ax[0].text(0, 0.80, "record binary 0.794", fontsize=7); ax[0].axhline(0.56, c="g", ls=":"); ax[0].text(0, 0.57, "X3 win 0.56", fontsize=7, color="g")
ax[1].axhline(6.13, c="k", ls="--"); ax[1].text(0, 6.2, "record binary 6.13", fontsize=7); ax[1].axhline(4.35, c="g", ls=":"); ax[1].text(0, 4.4, "X3 win 4.35", fontsize=7, color="g")
fig.suptitle("§79 ALDGAP (sp40, F1 restart, binR78): switching one key back to legacy. org_tc_scheme is implemented by the record binaries, so the record-equivalent legacy set is the six keys (AL6D = 0.794 / 6.13)"); fig.tight_layout(); fig.savefig(O + "hg_t2_fig151_r79_aldgap_keys.png", dpi=110); plt.close()
# fig152: net min L1-5 Aug-Aug and the legacy-thermal reference
G = {t: json.load(open(D + f"data79/g_{t}.json")) for t in ("F1", "INITA", "B6")}; nm = {"F1": ("N2_T_R78_FA", "N2_T_R78_FB"), "INITA": ("N2_T_R79_IA", "N2_T_R79_IB"), "B6": ("N2_T_R79_BA", "N2_T_R79_BB")}
rec = {"F1": (0.200, 0.256), "INITA": (0.427, None), "B6": (0.135, None)}
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6)); x = np.arange(3); w = 0.2
a = [G[t][nm[t][0]]["netnmin_org_eq"]["mean_Aug2Aug_L1_5"] for t in G]; b = [G[t][nm[t][1]]["netnmin_org_eq"]["mean_Aug2Aug_L1_5"] for t in G]
ax[0].bar(x - 1.5 * w, [rec[t][0] for t in G], w, color="lightgray", label="record legacy thermal, off (p-lineage, col. total)"); ax[0].bar(x - .5 * w, [rec[t][1] or 0 for t in G], w, color="gray", label="record legacy, mode 1 (F1 only)")
ax[0].bar(x + .5 * w, a, w, color="tab:blue", label="as written, off"); ax[0].bar(x + 1.5 * w, b, w, color="tab:red", label="as written, mode 1")
ax[0].axhspan(0.3, 0.9, color="green", alpha=.08); ax[0].axhline(0.42, c="k", ls="--"); ax[0].set_xticks(x); ax[0].set_xticklabels(list(G)); ax[0].set_title("NETNMIN organic L1-5, Aug-Aug (gN m-2 yr-1); band 0.3-0.9, target 0.42"); ax[0].legend(fontsize=6)
npp_a = [G[t][nm[t][0]]["gate_eq"]["NPP"] for t in G]; npp_b = [G[t][nm[t][1]]["gate_eq"]["NPP"] for t in G]
ax[1].bar(x - w / 2, npp_a, w, color="tab:blue"); ax[1].bar(x + w / 2, npp_b, w, color="tab:red"); ax[1].set_xticks(x); ax[1].set_xticklabels(["F1 (-0.5 %)", "INITA (-0.9 %)", "B6 (-1.8 %)"]); ax[1].set_ylim(100, 145); ax[1].set_title("NPP (gC m-2 yr-1), last 100 eq yr: off (blue) vs mode 1 (red)")
fig.suptitle("§79 gates: under the as-written thermal state mode 1 lowers net min in all three starts"); fig.tight_layout(); fig.savefig(O + "hg_t2_fig152_r79_gates_netmin_npp.png", dpi=110); plt.close()
# fig153: deep layer AVLN pool
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
ref = {"F1": (140, 0.44, "record F1 pool 0.44 g (y140)"), "INITA": (950, 3.45, "record INITA pool 3.45 g (y950-999)"), "B6": (400, 0.85, "record B6 pool 0.85 g (y400)")}
for i, t in enumerate(G):
    for k, c_, l in ((0, "tab:blue", "as written, off"), (1, "tab:red", "as written, mode 1")):
        p = G[t][nm[t][k]]["pool_eq"]["deep_max_layer_by_year"]; ys = sorted(int(y) for y in p); ax[i].plot(ys, [p[str(y)]["avln"] for y in ys], "o-", c=c_, label=l)
    ax[i].plot([ref[t][0]], [ref[t][1]], "k*", ms=12, label=ref[t][2]); ax[i].set_yscale("log"); ax[i].set_title(t + ": largest AVLN layer below 0.5 m (g N m-2)"); ax[i].set_xlabel("eq year"); ax[i].legend(fontsize=7)
fig.suptitle("§79 (d): the thaw-front stranded AVLN pool of the legacy-thermal records (stars) does not form under the as-written physics (INITA off reaches 0.27 g, mode 1 about 0.02 g)"); fig.tight_layout(); fig.savefig(O + "hg_t2_fig153_r79_stranded_pool.png", dpi=110)
