# §133c: gates T1-T8 from an133a.json / an133b.json and figure 232.
import json, sys, numpy as np
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = Path.home(); R = H / "tem-dev/hg_t2/regr133"; d = json.load(open(R / "an133a.json")); idn = json.load(open(R / "an133b.json")); ri = json.load(open(H / "tem-dev/hg_t2/regr132/an132a.json"))["RI"]
C, P = d["N2_T_R133_C"], d["N2_T_R133_P"]; ar = lambda o, k: np.array(o[k])
def win(o, k, a, b): return float(np.mean(ar(o, k)[a:b]))
W = {"y1-100": (0, 100), "y101-200": (100, 200), "y201-300": (200, 300)}; G = {}
# T1
G["T1"] = {"ugg_y51-100": [C["y51-100"]["ugg"], P["y51-100"]["ugg"]], "pass": P["y51-100"]["ugg"] >= 2.0, "ugg_y201-300": [C["y201-300"]["ugg"], P["y201-300"]["ugg"]], "years_below_2_of_300": [int((ar(C, "series_ugg") < 2).sum()), int((ar(P, "series_ugg") < 2).sum())],
           "slope_pct_per100_y1-300": []}
for nm, o in (("C", C), ("P", P)):
    s = ar(o, "series_ugg"); x = np.arange(300); p = np.polyfit(x, s, 1); res = s - np.polyval(p, x); se = np.sqrt(np.sum(res ** 2) / 298 / np.sum((x - x.mean()) ** 2)); G["T1"]["slope_pct_per100_y1-300"].append([float(p[0] * 100), float(se * 196), float(p[0] * 100 / s.mean() * 100)])
G["T1"]["by_layer_y201-300"] = {k: [C["y201-300"][k], P["y201-300"][k]] for k in ("L1", "L2", "L3")}
# T2, T3, T5, T6, T8 on 100-yr windows
t2 = {}; t3 = {}; t5 = {}; t6 = {}; t8 = {}
for lab, (a, b) in W.items():
    t2[lab] = {"NPP_ratio": win(P, "series_npp", a, b) / win(C, "series_npp", a, b), "GPP_ratio": win(P, "series_gpp", a, b) / win(C, "series_gpp", a, b)}
    t3[lab] = win(P, "series_din", a, b) / win(C, "series_din", a, b)
    t5[lab] = {k: win(P, "series_" + k, a, b) / win(C, "series_" + k, a, b) for k in ("st", "lab", "org")}
    t6[lab] = win(P, "series_cnorg", a, b) - win(C, "series_cnorg", a, b); t8[lab] = win(P, "series_ald", a, b) - win(C, "series_ald", a, b)
G["T2"] = {"ratios": t2, "pass": all(abs(v - 1) <= 0.10 for w in t2.values() for v in w.values())}
G["T3"] = {"DIN_ratio": t3, "pass": all(v <= 1.02 for v in t3.values())}
G["T4"] = {"closure": {k: [C[k]["closure"]["closure"], P[k]["closure"]["closure"], C[k]["closure"]["residual_max_abs"], P[k]["closure"]["residual_max_abs"]] for k in ("y1-300",)}, "events_C": C["events"], "events_P": P["events"],
           "pass": P["y1-300"]["closure"]["closure"] == "closed" and P["events"]["safetynet_events"] == 0 and P["events"]["veg_integrator_giveups"] == 0 and P["events"]["nstarve_giveups"] == 0 and P["events"]["nstarve_flags"] == 0}
G["T5"] = {"ratios": t5, "pass": all(abs(v - 1) <= 0.10 for w in t5.values() for v in w.values()), "ORG_share": {k: [C[k]["ORG_share_of_ST_LAB"], P[k]["ORG_share_of_ST_LAB"]] for k in ("y51-100", "y201-300")}}
G["T6"] = {"diff_P_minus_C": t6, "pass": all(abs(v) <= 2 for v in t6.values())}
G["T8"] = {"ALD_diff_P_minus_C_m": t8, "pass": all(abs(v) <= 0.02 for v in t8.values())}
G["T7"] = {"off_identity": {"vars": idn["Z0_vs_C"]["n_vars"], "identical": idn["Z0_vs_C"]["n_identical"], "csv": idn.get("csv")}, "50+50_vs_P100": [idn["AB_vs_P100"]["n_vars"], idn["AB_vs_P100"]["n_identical"]], "50+50_vs_P_first100": [idn["AB_vs_P_first100"]["n_vars"], idn["AB_vs_P_first100"]["n_identical"]],
           "restart_differences": idn["restart_B50_vs_P100"]["different"], "restart_vars": idn["restart_B50_vs_P100"]["n_vars"], "sidecars_equal": idn["restart_sidecars_equal"]}
G["T7"]["pass"] = idn["Z0_vs_C"]["n_vars"] == idn["Z0_vs_C"]["n_identical"] and not idn["AB_vs_P100"]["different"] and not idn["AB_vs_P_first100"]["different"] and not idn["restart_B50_vs_P100"]["different"] and all(idn["restart_sidecars_equal"].values())
for k in ("T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8"): print(k, "PASS" if G[k]["pass"] else "FAIL", json.dumps({a: b for a, b in G[k].items() if a != "pass"}, default=float)[:700])
json.dump(G, open(R / "gates133.json", "w"), default=float, indent=1)
# figure 232
def sm(x, n=10):
    x = np.asarray(x); y = np.convolve(x, np.ones(n) / n, "valid"); return y, np.arange(len(y)) + (n + 1) / 2
fig, ax = plt.subplots(2, 2, figsize=(16, 10.5)); a = ax[0, 0]; a.axhspan(2, 24, color="#cfe8cf", alpha=0.6, label="band 2-24")
xr = np.arange(1, 301); a.plot(xr, ri["series_org_ugg"], color="#999", lw=0.6, alpha=0.5); y, x = sm(ri["series_org_ugg"]); a.plot(x, y, color="#555", lw=2, label="RI chain y1-300 (earlier)")
for nm, o, col in (("C control (keys unchanged)", C, "#4c72b0"), ("P: + n_avln_pool 1, n_sink_budget 2", P, "#c44e52")):
    s = o["series_ugg"]; a.plot(300 + np.arange(1, 301), s, color=col, lw=0.6, alpha=0.4); y, x = sm(s); a.plot(300 + x, y, color=col, lw=2.2, label=nm); y, x = sm(o["series_ugg_alt"]); a.plot(300 + x, y, color=col, lw=1.2, ls="--", label=nm.split(" ")[0] + " (C/0.5 mass, sensitivity)")
a.axvline(300.5, color="k", lw=0.8); a.set_yscale("log"); a.set_ylim(0.7, 6); a.set_yticks([0.7, 1, 1.5, 2, 3, 4, 6]); a.set_yticklabels(["0.7", "1", "1.5", "2", "3", "4", "6"]); a.set_xlabel("RI model year (arms start at the RI year-300 restart)"); a.set_ylabel("organic AVLN, ug/g (record conversion)"); a.set_title("(a) organic mean, 10-yr means"); a.legend(fontsize=7.5, loc="upper right"); a.grid(alpha=0.3, which="both")
b = ax[0, 1]; b.axhspan(2, 24, color="#cfe8cf", alpha=0.6)
for j, (lay, ls) in enumerate((("L1 fibric 3 cm", "-"), ("L2 fibric 7 cm", "--"), ("L3 humic 14 cm", ":"))):
    for nm, o, col in (("C", C, "#4c72b0"), ("P", P, "#c44e52")):
        s = np.array(o["series_L"])[:, j]; y, x = sm(s); b.plot(x, y, color=col, ls=ls, lw=2, label=f"{nm} {lay}")
b.set_yscale("log"); b.set_ylim(0.3, 60); b.set_xlabel("extension year"); b.set_ylabel("ug/g"); b.set_title("(b) by layer: P moves the AVLN into L1 (above 24); L2 and L3 fall"); b.legend(fontsize=7, ncol=2); b.grid(alpha=0.3, which="both")
c = ax[1, 0]; wl = ["y51-100", "y201-300"]; w = 0.12; xs = np.arange(2)
for i, (k, col) in enumerate((("ST", "#8172b2"), ("LAB", "#dd8452"), ("ORG", "#55a868"))):
    for j, (nm, o, hat) in enumerate((("C", C, ""), ("P", P, "//"))): c.bar(xs + (i * 2 + j - 2.5) * w, [o[x][k] for x in wl], w, color=col, hatch=hat, edgecolor="k", lw=0.5, label=f"{k} {nm}")
c.set_xticks(xs); c.set_xticklabels([f"{x}\nNPP C/P {C[x]['NPP']:.1f}/{P[x]['NPP']:.1f}, GPP {C[x]['GPP']:.0f}/{P[x]['GPP']:.0f}\nORG share C/P {C[x]['ORG_share_of_ST_LAB']:.3f}/{P[x]['ORG_share_of_ST_LAB']:.3f}" for x in wl], fontsize=8); c.set_ylabel("g N m-2 yr-1"); c.set_title("(c) plant N uptake (structural, labile, organic); hatched = P"); c.legend(fontsize=7, ncol=3); c.grid(alpha=0.3, axis="y")
dd = ax[1, 1]; 
for nm, o, col in (("C", C, "#4c72b0"), ("P", P, "#c44e52")):
    y, x = sm(o["series_cnorg"]); dd.plot(x, y, color=col, lw=2, label=f"organic C:N {nm}")
dd.set_xlabel("extension year"); dd.set_ylabel("organic C:N (SHLWC+DEEPC)/ORGN"); d2 = dd.twinx()
for nm, o, col in (("C", C, "#4c72b0"), ("P", P, "#c44e52")):
    y, x = sm(o["series_ald"]); d2.plot(x, y, color=col, lw=1.3, ls="--", label=f"ALD {nm}")
d2.set_ylabel("ALD (m), dashed"); dd.set_title("(d) organic C:N and ALD, 10-yr means"); h1, l1 = dd.get_legend_handles_labels(); h2, l2 = d2.get_legend_handles_labels(); dd.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="center right"); dd.grid(alpha=0.3)
fig.suptitle("Fig 232 - item 3 test (§133): n_avln_pool 1 + n_sink_budget 2 vs paired control, 300 yr from the RI year-300 restart (binR110)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, 0.96]); fig.savefig(sys.argv[1], dpi=120)
