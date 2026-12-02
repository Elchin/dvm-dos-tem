#!/usr/bin/env python3
"""§101 figures (box): fig201 B2a 21/active-only arm vs the continuous gate-3 reference; fig202 restart hand-over state differences (dump at the hand-over)."""
import json, re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open("data/dataN101_b2a_A21.json")); S8 = json.load(open("data/dataN101_s8_A21.json")); a, r = R["arm"], R["ref"]; y = np.arange(1, 301)
fig, ax = plt.subplots(2, 2, figsize=(12, 8))
q = ax[0, 0]; ra = np.array(a["npp"]) / np.array(r["npp"]); rm = np.convolve(a["npp"], np.ones(10) / 10, "valid") / np.convolve(r["npp"], np.ones(10) / 10, "valid")
q.plot(y, ra, lw=.5, color="0.6", label="annual"); q.plot(np.arange(10, 301), rm, lw=1.2, label="10-yr running mean"); q.axhspan(.9, 1.1, color="g", alpha=.12); q.axvspan(201, 300, color="0.9", zorder=0)
q.set_ylabel("NPP arm / reference"); q.legend(fontsize=8); q.set_title("(a) NPP pulse: G3 NPP +%.1f %% (yrs 201-300), +%.1f %% (1-100); never settles inside ±10 %%\nX3 band: NPP %.1f inside 109-181 (target 144.9)" % (100 * R["G3_NPP"]["w201_300"], 100 * R["G3_NPP"]["y1_100"], R["X3_band"]["NPP_w"]), fontsize=9)
q = ax[0, 1]; q.plot(y, a["actm"], label="arm, active mineral AVLN"); q.plot(y, r["actm"], label="ref, active mineral AVLN"); q.plot(y, a["org"], lw=.7, label="arm, organic AVLN"); q.plot(y, r["org"], lw=.7, label="ref, organic AVLN")
q.set_ylabel("g N m$^{-2}$"); q.legend(fontsize=7); s = R["stranding"]; q.set_title("(b) stranding flag %s: active mineral AVLN x%.2f, organic x%.2f (yrs 201-300; limit 2x)" % ("RAISED" if s["flag"] else "clear", s["actmin_ratio"], s["org_ratio"]), fontsize=9)
q = ax[1, 0]
for i, c in zip(sorted(a["cn"], key=int), plt.cm.viridis(np.linspace(0, .9, len(a["cn"])))):
    q.plot(y, a["cn"][i], color=c, label="L%s arm (drift %+.1f %%/100y; ref %+.1f)" % (i, a["CN_drift_pct_per100y"][i], r["CN_drift_pct_per100y"][i])); q.plot(y, r["cn"][i], color=c, ls=":", lw=.8)
q.set_yscale("log"); q.set_ylabel("C:N (dotted = reference)"); q.legend(fontsize=7); q.set_title("(c) B2a layers L4-L8 (+%.0f g N at C:N 21, active band): C:N relaxes back" % R["added"], fontsize=9)
q = ax[1, 1]; sc = S8["N2_T_R101_W_A21"]["score8"] if "N2_T_R101_W_A21" in S8 else None
txt = ["§8 vs continuous gate-3 reference (yrs 201-300):"]
o = S8.get("N2_T_R101_W_A21", {}); s8 = o.get("score8", {}); gf = [k for k, v in o.get("gates", {}).items() if not v]
txt += ["(a) uptake %+.1f %%  %s" % (100 * s8.get("a_dU_rel", np.nan), s8.get("a", "")), "(b) CN_org ratio %.3f  %s" % (s8.get("b_CNorg_ratio", np.nan), s8.get("b", "")), "(c) org µg/g ratio %.2f  %s" % (s8.get("c_orgugg_ratio", np.nan), s8.get("c", "")),
        "carried: %s; gates failed: %s" % (s8.get("carried"), ", ".join(gf) if gf else "see sec101"), "", "N retained at yr 300: %.0f of %.0f g N (%.0f %%)" % (R["N_retained"]["d_totN_y300"], R["added"], 100 * R["N_retained"]["frac_of_added"]),
        "C:N drift within reference: " + ", ".join("L%s %s" % (k, "ok" if v else "no") for k, v in R["CN_drift_ok"].items())]
q.axis("off"); q.text(0, .95, "\n".join(txt), va="top", fontsize=9, family="monospace"); q.set_title("(d) scoring summary", fontsize=9)
fig.suptitle("Fig 201 (§101 item 4): B2a warm start, C:N 21, active-only band, vs a continuous gate-3 reference from the same G3T copy (300 yr, binR101)", fontsize=10); fig.tight_layout()
fig.savefig("hg_t2_fig201_s101_b2a_minimal.png", dpi=110)
H = json.load(open("data/dataN101_hand_diff.json"))
def grp(k):
    if any(p in k for p in ("nextl", "prevl", ".cd", ":cd", "edall", "bdall", ":md", ":fd", "tkdata", "que", "climate", "chtlu", "year_tkdata", "?(unindexed")): return "pointers / containers (no state)"
    if re.search(r"\.y_|:y_", k): return "yearly diagnostics (y_*)"
    if re.search(r"\.m_|:m_|daily_|\.d_|:d_", k) and "LAYER" not in k: return "monthly / daily env and bgc structs (d_*, m_*)"
    if k.startswith("LAYER"): return "ground layer derived fields (z, tcond, frozenfrac, maxice, ...)"
    if "monthsfrozen" in k or "rtfrozendays" in k: return "per-PFT ed[i] frozen counters"
    return "module internals (soilenv incl. enthalpy memory, soilbgc, vegbgc, vegenv, veg, fire, ground)"
G = {}
for k, v in H.items(): G[grp(k)] = G.get(grp(k), 0) + v["n"]
fig, ax = plt.subplots(1, 1, figsize=(12, 5.6)); ks = sorted(G, key=G.get)
ax.barh(range(len(ks)), [G[k] for k in ks], color=["0.7" if "pointer" in k else "C0" for k in ks]); ax.set_yticks(range(len(ks))); ax.set_yticklabels(ks, fontsize=8); ax.set_xscale("log"); ax.set_xlabel("8-byte words that differ (in-process state at the start of yr 2 vs state after the restart hand-over)")
ax.set_title("Fig 202 (§101 item 2): what the eq restart hand-over does not carry\n(debug dump, binR101d; the 2+1-yr chain differs from month 0)\nprime suspect (not yet confirmed by a run): thermal_solver 1 enthalpy memory not in the restart\n(Soil_Env: enth_have_last=false, enth_init_pending=true -> Option C re-projection at the first step)", fontsize=9)
fig.tight_layout(); fig.savefig("hg_t2_fig202_s101_handover_dump.png", dpi=110); print(G)
