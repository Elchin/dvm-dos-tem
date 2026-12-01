#!/usr/bin/env python3
"""§85 figures from data85/an85{e,g,h}.json and data83/an83x.json -> figs/hg_t2_fig166_r85_bnf015_rebuild.png, hg_t2_fig167_r85_handover.png"""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
B = Path("/workspace/hg/nloss"); E = json.load(open(B / "data85/an85e.json")); G = json.load(open(B / "data85/an85g.json")); H = json.load(open(B / "data85/an85h.json")); X = json.load(open(B / "data83/an83x.json"))
b, r = E["baseline_F1SPIN"], E["bnf0.15_rebuild"]; yrs = np.arange(0, 1810, 10) + 1
fig, ax = plt.subplots(2, 2, figsize=(13, 8.6))
a = ax[0, 0]
for lab, d, c in (("baseline (bnf_asym 0.6)", b, "#1f77b4"), ("rebuild (bnf_asym 0.15)", r, "#d62728")):
    a.plot(yrs, d["series"]["NINPUT"], "-", c=c, lw=1.6, label=lab + " input"); a.plot(yrs, d["series"]["NLOST"], "--", c=c, lw=1.2, label=lab + " lost")
a.set_xlabel("eq year (pr100 + eq; baseline = 1000 + 500 + 310 restarts)"); a.set_ylabel("g N m-2 yr-1"); a.set_title("N input and N lost: loss follows AVLN, not the input", fontsize=9); a.legend(fontsize=7); a.set_ylim(0, 0.68)
a = ax[0, 1]
for lab, d, c in (("baseline", b, "#1f77b4"), ("rebuild", r, "#d62728")):
    o = np.array(d["series"]["ORGN"]); a.plot(yrs[2:], (o[2:] / o[2:12].mean() - 1) * 100, "-", c=c, label=lab + " ORGN (% of yr 21-120 mean)")
a.set_xlabel("eq year (one sampled year per decade)"); a.set_ylabel("ORGN change, %"); a.set_title("ORGN drift (yr 1711-1810: baseline +0.55, rebuild +0.22 %%/100 yr); NPP baseline %.0f -> rebuild %.0f" % (b["y1711-1810"]["NPP"], r["y1711-1810"]["NPP"]), fontsize=8); a.legend(fontsize=7)
a = ax[1, 0]; lab = ["baseline\nF1SPIN", "rebuild\nbnf_asym 0.15"]; gg = [G["F1SPIN"], G["BNF015"]]; x = np.arange(2); w = 0.25
a.bar(x - w, [abs(g["soilC_drift"]) for g in gg], w, color="#8c564b", label="|soil C drift| %/100 yr"); a.bar(x, [abs(g["soilN_drift"]) for g in gg], w, color="#2ca02c", label="|soil N drift| %/100 yr"); a.bar(x + w, [g["gain_over_input"] for g in gg], w, color="#7f7f7f", label="gain / N input")
a.axhline(0.5, c="k", ls="--", lw=0.8); a.text(1.35, 0.51, "L2 gate 0.5", fontsize=7, ha="right")
for i, g in enumerate(gg): a.text(i, 0.80, "drift gate %s\nbudget %s" % (g["drift_gate"], g["closure"]), ha="center", fontsize=7)
a.set_xticks(x); a.set_xticklabels(lab); a.set_ylim(0, 0.95); a.set_title("gate with closure (yr 1711-1810): both fail the drift gate", fontsize=9); a.legend(fontsize=7, loc="lower center")
a = ax[1, 1]; mm = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]; nb = E["netmin"]["bnf0.15_rebuild_B_y1210-1309"]; nl = E["netmin"]["baseline_probe_BL_y5-24"]; xx = np.arange(12)
for lab, d, c, ls in (("rebuild raw", nb, "#d62728", "-"), ("rebuild post", nb, "#d62728", ":"), ("baseline raw", nl, "#1f77b4", "-"), ("baseline post", nl, "#1f77b4", ":")):
    k = 0 if "raw" in lab else 1; a.plot(xx, [d["by_month_L1_5"][m][k] for m in ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]], ls, c=c, label=lab)
a.set_xticks(xx); a.set_xticklabels(mm); a.axhline(0, c="k", lw=0.5); a.set_ylabel("net N mineralisation L1-5, g N m-2 per month"); a.set_title("net min L1-5 (annual raw/post): rebuild %.3f/%.3f, baseline %.3f/%.3f (target 0.42)" % (nb["L1_5"]["net_raw"], nb["L1_5"]["net_post"], nl["L1_5"]["net_raw"], nl["L1_5"]["net_post"]), fontsize=8); a.legend(fontsize=7)
plt.tight_layout(); plt.savefig(B / "figs/hg_t2_fig166_r85_bnf015_rebuild.png", dpi=110); plt.close()
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
d = np.array(H["water_daily.csv"]["days0_80"]); a = ax[0]; dw = np.abs(d[:, 3] - d[:, 6]); a.semilogy(d[:, 0], np.where(dw > 0, dw, np.nan), "o-", ms=3, c="#d62728")
a.set_xlabel("sp day"); a.set_ylabel("|W_snow union-from-restart - X3 in-process| mm"); a.set_title("water: identical for 59 days, first difference on day 59 (the day after a 15 mm snowfall)", fontsize=8)
for t in d[d[:, 1] > 0][:, 0]: a.axvline(t, c="#1f77b4", lw=0.6, alpha=0.6)
a.text(0.02, 0.97, "blue lines: snowfall days", fontsize=7, transform=a.transAxes, va="top")
a = ax[1]; s = d[50:70]; a.plot(s[:, 0], (s[:, 2] - s[:, 5]) / s[:, 5] * 1e3, "o-", c="#d62728"); a.axhline(0, c="k", lw=0.5); a.set_xlabel("sp day"); a.set_ylabel("snow sublimation, restart-run minus X3, per mille"); a.set_title("snow sublimation (0.076 mm d-1) is the first variable that differs, by 0.24 per mille", fontsize=8)
a = ax[2]; dv = list(X["restart_sp"]["differing"]); cls = {"snow/soil thermal + water (TS,DZ,ICE,LIQ,RHO)": [v for v in dv if v[:2] in ("TS", "DZ", "IC", "LI", "RH")], "soil C, N pools": [v for v in dv if v in ("rawc", "soma", "sompr", "somcr", "orgn", "avln")],
       "vegetation state": [v for v in dv if v in ("vegc", "strn", "labn", "lai", "vegC2N", "foliagemx")], "phenology / running memory (topt, eetmx, unnormleaf*, growingttime, prvltrfcn)": [v for v in dv if v in ("topt", "toptA", "eetmx", "eetmxA", "growingttime", "growingttimeA", "unnormleaf", "unnormleafmx", "unnormleafmxA", "prvltrfcnA")]}
assert sum(len(v) for v in cls.values()) == len(dv), (len(dv), {k: len(v) for k, v in cls.items()})
a.barh(range(len(cls)), [len(v) for v in cls.values()], color=["#1f77b4", "#8c564b", "#2ca02c", "#9467bd"]); a.set_yticks(range(len(cls))); a.set_yticklabels([k.split(" (")[0] for k in cls], fontsize=7); a.invert_yaxis()
a.set_xlabel("restart-sp.nc variables that differ after 200 sp yr\n(%d of 63; the other 32 identical)" % len(dv), fontsize=8); a.set_title("end-of-sp differences are the consequence, not the cause", fontsize=8)
for i, v in enumerate(cls.values()): a.text(len(v) + 0.2, i, str(len(v)), va="center", fontsize=8)
plt.tight_layout(); plt.savefig(B / "figs/hg_t2_fig167_r85_handover.png", dpi=110); plt.close(); print("ok")
