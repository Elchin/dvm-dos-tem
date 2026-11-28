#!/usr/bin/env python3
"""Section 57 (web-only, 0 core-h): published cold-season CO2 efflux at Toolik/Imnavait vs model winter RHSOM. Writes an57_obs.json and fig108."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = "/workspace/hg/nloss/data/winterco2/"; F = "/workspace/hg/nloss/figs/"; M = json.load(open(D + "an57.json"))
C = 12.011 / 44.01  # g C per g CO2
# (label, group, lo, hi, window, quantity, verified_from)
OBS = [
 ("Fahnestock 1998 JGR, Toolik region, 9 communities, snow-diffusion, 235 d", "soil efflux (snow-diffusion/chamber), Toolik", 1.3, 10.9, "snow-covered season 235 d (Mar-Apr rates scaled)", "soil CO2 efflux (root+microbial)", "abstract + body text"),
 ("Fahnestock 1999 GBC, acidic tussock (Toolik), 76.8 g CO2", "soil efflux (snow-diffusion/chamber), Toolik", 76.8 * C, 76.8 * C, "non-growing season 240-243 d (Nov-May interpolation)", "soil CO2 efflux", "Table 1 in abstract page text"),
 ("Fahnestock 1999 GBC, all 9 Toolik communities (2.0-96.7 g CO2)", "soil efflux (snow-diffusion/chamber), Toolik", 2.0 * C, 96.7 * C, "non-growing season 240-243 d", "soil CO2 efflux", "abstract + Table 1"),
 ("Sullivan 2008 JGR, Toolik Lake tussock, continuous, 2006-07", "soil efflux (snow-diffusion/chamber), Toolik", 24.0, 24.0, "snow-covered season", "soil CO2 efflux", "abstract"),
 ("Schimel 2006 AAAR, Toolik-region moist tundra: lab-based MODEL production, 120 (overestimates in situ by up to 2-3x)", "model/lab production (not flux)", 120.0 / 3, 120.0, "winter", "microbial CO2 production, model", "abstract (the 40-120 span is my arithmetic)"),
 ("Euskirchen 2012 Ecosphere, Imnavait dry heath, eddy cov. ER (via Grogan 2012)", "ecosystem (eddy covariance ER), Imnavait", 98.0, 113.0, "Sep-May", "ecosystem respiration (incl. plants)", "secondary: Grogan 2012 AAAR p. 453"),
 ("Euskirchen 2012 Ecosphere, Imnavait wet sedge, eddy cov. ER (via Grogan 2012)", "ecosystem (eddy covariance ER), Imnavait", 132.0, 137.0, "Sep-May", "ecosystem respiration (incl. plants)", "secondary: Grogan 2012 AAAR p. 453"),
 ("Oechel 2014 JGR-B, Atqasuk tussock (not Toolik), non-summer net NEE", "ecosystem (eddy covariance NEE), other North Slope", 37.9, 37.9, "non-summer seasons (net radiation definition)", "net ecosystem exchange", "abstract (AmeriFlux page)"),
 ("Commane 2017 PNAS, North Slope Oct-Dec land flux 0.24 -> 0.43 umol m-2 s-1 (my conversion x92 d)", "atmospheric/regional", 0.24 * 86400 * 12.011e-6 * 92, 0.43 * 86400 * 12.011e-6 * 92, "Oct-Dec only (92 d)", "net land flux (incl. plants)", "stated flux in text; conversion mine"),
 ("Natali 2019 NCC, RECCAP tundra+northern boreal region, Oct-Apr", "regional synthesis (Oct-Apr)", 64.0, 64.0, "Oct-Apr", "soil/ecosystem winter CO2 flux, BRT upscaling", "text"),
 ("Natali 2019 NCC, permafrost domain 1662 Tg C / 16.95e6 km2 (+-813 Tg = +-48)", "regional synthesis (Oct-Apr)", 98.0 - 48.0, 98.0 + 48.0, "Oct-Apr", "soil/ecosystem winter CO2 flux", "text; per-area derived by me"),
 ("Natali 2019 NCC, earlier in-situ RECCAP estimate", "regional synthesis (Oct-Apr)", 24.0, 41.0, "winter", "in situ", "text"),
]
json.dump([dict(label=a, group=b, lo=lo, hi=hi, window=w, quantity=q, verified=v) for a, b, lo, hi, w, q, v in OBS], open(D + "an57_obs.json", "w"), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(21, 7.4), gridspec_kw=dict(width_ratios=[2.1, 1]))
groups = list(dict.fromkeys(o[1] for o in OBS)); gc = dict(zip(groups, ["C2", "C4", "C1", "C0", "C5", "C7", "C3"][:len(groups)])); y = 0; yt = []; yl = []
for o in OBS[::-1]:
    lo, hi = o[2], o[3]
    if hi - lo < 0.5: ax[0].plot([lo], [y], "o", color=gc[o[1]], ms=9)
    else: ax[0].plot([lo, hi], [y, y], "-", lw=7, color=gc[o[1]], solid_capstyle="butt", alpha=0.85)
    ax[0].text(max(hi, lo) + 3, y, f"{lo:.1f}" if hi - lo < 0.5 else f"{lo:.1f}-{hi:.1f}", va="center", fontsize=7.5); yt.append(y); yl.append(o[0]); y += 1
ax[0].set_yticks(yt); ax[0].set_yticklabels(yl, fontsize=7.2)
m0, m1 = M["mode0"]["windows"], M["mode1"]["windows"]
ax[0].axvspan(m0["Nov-Apr"]["gC"], m0["Sep-May (Euskirchen 2012 definition)"]["gC"], color="C3", alpha=0.13, label=f"model rh_frozen_mode 0 (soil RH): Nov-Apr {m0['Nov-Apr']['gC']:.0f} ... Sep-May {m0['Sep-May (Euskirchen 2012 definition)']['gC']:.0f}")
ax[0].axvspan(m1["Nov-Apr"]["gC"], m1["Sep-May (Euskirchen 2012 definition)"]["gC"], color="C0", alpha=0.13, label=f"model rh_frozen_mode 1 (soil RH): Nov-Apr {m1['Nov-Apr']['gC']:.0f} ... Sep-May {m1['Sep-May (Euskirchen 2012 definition)']['gC']:.0f}")
for v, c in ((m0["Oct-Apr (Natali 2019 definition)"]["gC"], "C3"), (m1["Oct-Apr (Natali 2019 definition)"]["gC"], "C0")): ax[0].axvline(v, color=c, ls="--", lw=1)
ax[0].set_xlabel("g C m$^{-2}$ per cold season (window differs by study; dashed = model Oct-Apr)"); ax[0].set_xlim(0, 175); ax[0].legend(loc="lower right", fontsize=8)
ax[0].set_title("Published cold-season CO2 efflux (Toolik/Imnavait and context) vs model soil heterotrophic respiration\ncolour = method group; soil efflux contains root respiration, EC ER/NEE contain plant respiration", fontsize=9)
for g, c in gc.items(): ax[0].plot([], [], "s", color=c, label=g)
h, l = ax[0].get_legend_handles_labels(); ax[0].legend(h, l, loc="upper right", fontsize=7)
mo = np.arange(12); lab = list("JFMAMJJASOND")
ax[1].bar(mo - 0.2, M["mode0"]["monthly_mean_gC"], 0.4, color="C3", label=f"mode 0 (annual {M['mode0']['annual']:.0f})"); ax[1].bar(mo + 0.2, M["mode1"]["monthly_mean_gC"], 0.4, color="C0", label=f"mode 1 (annual {M['mode1']['annual']:.0f})")
ax[1].set_xticks(mo); ax[1].set_xticklabels(lab); ax[1].set_ylabel("model RHSOM g C m$^{-2}$ per month (yr 150-199 mean)"); ax[1].legend(fontsize=8)
ax[1].set_title("Model monthly soil RH: mode 0 keeps 6-8 g C/month through Nov-Apr;\nmode 1 about 1.3-3 (Nov-Apr 40.2 vs 10.8, Oct-Apr 50.6 vs 16.8 g C)", fontsize=9)
fig.suptitle("Section 57 WINCO2: published winter CO2 efflux vs model cold-season RH (web only, 0 core-h; not adopted)", fontsize=10); fig.tight_layout(); fig.savefig(F + "hg_t2_fig108_winter_co2_obs.png", dpi=130); print("ok")
