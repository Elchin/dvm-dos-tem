#!/usr/bin/env python3
"""§81 figures (box side; reads data81/*.json). fig157 TRBAG, fig158 WINTERMIN (monthly gross/immob/T/RHSOM), fig159 SPINCONV. usage: figR81.py"""
import json, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data81/"; F = "/workspace/hg/nloss/figs/"; L = lambda n: json.load(open(D + n))
T = L("an81t.json"); A = L("an81a.json"); S0 = L("an81s0.json"); arms = ["F1_A", "F1_B", "INITA_A", "INITA_B", "B6_A", "B6_B"]; lab = [a.replace("_", "\n") for a in arms]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
for a, (w, ttl, obs) in zip(ax, (("SEDGE", "Bag years Aug 1985 - Jul 1990 (n=5), obs wet sedge 0.43", 0.43), ("TUSS", "Bag years Aug 1990 - Jul 2006 (n=16), obs acidic tussock 0.42", 0.42))):
    x = np.arange(len(arms)); wd = 0.2
    for i, (nm, c) in enumerate((("humic", "#2e6f9e"), ("fibric", "#7fb069"), ("L1_5", "#d1a23b"))):
        v = [T[k][nm][w]["net_raw"][0] for k in arms]; e = [T[k][nm][w]["net_raw"][1] for k in arms]; a.bar(x + (i - 1) * wd, v, wd, yerr=e, color=c, capsize=2, label=f"net_raw {nm if nm != 'L1_5' else 'L1-5'} (scored)")
    a.scatter(x + wd, [T[k]["L1_5"][w]["net_post"][0] for k in arms], marker="D", color="k", s=18, zorder=5, label="standard NETNMIN L1-5 (not scored)")
    a.axhline(obs, color="r", ls="--", lw=1, label=f"obs {obs}"); a.axhline(0, color="k", lw=0.5); a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title(ttl, fontsize=9)
ax[0].set_ylabel("g N m-2 yr-1 (Aug-Jul)"); ax[0].legend(fontsize=7, loc="upper right"); ax[0].set_ylim(-0.15, 0.5); plt.tight_layout(); plt.savefig(F + "hg_t2_fig157_r81_trbag_bags.png", dpi=130); plt.close()
mo = ["Aug", "Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul"]; fig, ax = plt.subplots(2, 3, figsize=(14, 7))
for j, k in enumerate(("F1", "INITA", "B6")):
    a = ax[0, j]; x = np.arange(12); g = A[k]["A"]["L1_5"]["monthly"]; h = A[k]["A"]["humic"]["monthly"]
    a.bar(x - 0.2, g["gross_plain"], 0.4, color="#4c9f70", label="gross min, L1-5"); a.bar(x + 0.2, g["immob_plain"], 0.4, color="#c46a4a", label="immobilisation, L1-5")
    a.plot(x, h["gross_plain"], "-o", color="#1b5e3a", ms=3, label="gross, humic"); a.plot(x, h["immob_plain"], "-o", color="#8a2f12", ms=3, label="immob, humic"); a.set_xticks(x); a.set_xticklabels(mo, fontsize=7); a.set_title(f"{k} A (mode 1 off), sp y21-39", fontsize=9)
    b = a.twinx(); b.plot(x, A[k]["humic_layer_T_C_by_month_Aug2Jul"], "k:", label="humic layer T (C)"); b.axhline(0, color="gray", lw=0.5); b.set_ylabel("T (C)", fontsize=8)
    if j == 0: a.set_ylabel("g N m-2 month-1"); a.legend(fontsize=6, loc="upper center")
    c = ax[1, j]; c.plot(x, A[k]["rhsom_output_gC_by_month_Aug2Jul"], "-o", color="#555", ms=3, label="RHSOM output (all C respired)"); c.plot(x, A[k]["rh_seen_by_N_gC_by_month_Aug2Jul"], "-o", color="#d1a23b", ms=3, label="rh seen by the N routine (thawed share)")
    c.set_xticks(x); c.set_xticklabels(mo, fontsize=7); c.set_title("frozen-season C respired with no N flux: %.0f %% of annual RHSOM" % (100 * A[k]["C_respired_with_no_N_flux_share_of_annual_rhsom"]), fontsize=8)
    if j == 0: c.set_ylabel("g C m-2 month-1"); c.legend(fontsize=7)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig158_r81_wintermin.png", dpi=130); plt.close()
sp = L("an81s.json") if os.path.exists(D + "an81s.json") else {}
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
for k, c in (("F1_A", "#2e6f9e"), ("INITA_A", "#7fb069"), ("B6_A", "#d1a23b")):
    b = S0[k]["blocks"]; t = [(x["first_yr"] + x["last_yr"]) / 2 for x in b]; ax[0].plot(t, [abs(x["MINEC"]) for x in b], "-o", color=c, ms=3, label=f"{k} eq blocks")
    tau = S0[k]["tau_yr"]; tl = t[-1]; d0 = abs(S0[k]["fitted_last_block_drift"]); tt = np.linspace(tl, tl + 1500, 50); ax[0].plot(tt, d0 * np.exp(-(tt - tl) / tau), "--", color=c, lw=1)
    if k in sp: ax[0].plot([x["years"][0] + 49.5 for x in sp[k]["ext_blocks"]], [abs(x["MINEC_drift"]) for x in sp[k]["ext_blocks"]], "s", color=c, mfc="none", ms=7, label=f"{k} measured extension")
ax[0].axhline(0.5, color="r", ls=":", label="L2 threshold 0.5 %/100 yr"); ax[0].set_xlabel("eq year (block mid)"); ax[0].set_ylabel("|MINEC drift| %/100 yr"); ax[0].legend(fontsize=6); ax[0].set_title("Mineral soil C drift: eq blocks, exp. fit (dashed), measured +500 yr (squares)", fontsize=9)
names = [k for k in ("F1_A", "INITA_A", "B6_A") if k in sp]
for i, k in enumerate(names):
    b, a = sp[k]["before"], sp[k]["after"]; ax[1].bar(i * 3, b["soilC_drift_abs"], 0.8, color="#999", label="before (yr 901-1000)" if i == 0 else None); ax[1].bar(i * 3 + 1, a["soilC_drift_abs"], 0.8, color="#2e6f9e", label="after (yr 1401-1500)" if i == 0 else None)
ax[1].axhline(0.5, color="r", ls=":"); ax[1].set_xticks([i * 3 + 0.5 for i in range(len(names))]); ax[1].set_xticklabels(names); ax[1].set_ylabel("|total soil C drift| %/100 yr"); ax[1].set_title("L2 gate quantity before / after +500 yr", fontsize=9); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig159_r81_spinconv.png", dpi=130); plt.close(); print("figs ok")
