#!/usr/bin/env python3
"""§82 figures: fig160 F1SPIN drift chain; fig161 WINTERN (trap check, winter-N magnitude illustration, CO2 constraint bracket). reads data81/an81s0.json, data82/*.json"""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D2 = "/workspace/hg/nloss/data82/"; F = "/workspace/hg/nloss/figs/"; L = lambda p: json.load(open(p))
S0 = L("/workspace/hg/nloss/data81/an81s0.json")["F1_A"]; Z = L(D2 + "an82f.json"); S1 = L("/workspace/hg/nloss/data81/an81s.json")["F1_A"]
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.5))
t0 = [(b["first_yr"] + b["last_yr"]) / 2 for b in S0["blocks"]]; ax[0].plot(t0, [abs(b["soilC"]) for b in S0["blocks"]], "-o", ms=3, color="#999", label="soil C, original eq (blocks)")
tt = [950 + 100 * i for i in range(len(Z["soilC_blocks_from_901"]))]
ax[0].plot(tt, [abs(x) for x in Z["soilC_blocks_from_901"]], "-s", color="#2e6f9e", label="soil C, with +500 (s81) and +310 (s82) yr")
ax[0].plot(tt, [abs(x) for x in Z["soilN_blocks_from_901"]], "-^", color="#c46a4a", label="soil N (signed +, accumulating)")
ax[0].axhline(0.5, color="r", ls=":", label="L2 threshold 0.5 %/100 yr"); ax[0].set_xlabel("eq year (block mid)"); ax[0].set_ylabel("|drift| %/100 yr"); ax[0].set_title("F1 A: soil C converges (0.497 in yr 1711-1810), soil N does not (0.545)", fontsize=9); ax[0].legend(fontsize=7)
win = Z["windows"]; ks = list(win); ax[1].bar(range(len(ks)), [abs(win[k]["MINEC"]) for k in ks], 0.25, label="MINEC", color="#7fb069", align="edge"); ax[1].bar(np.arange(len(ks)) + 0.25, [abs(win[k]["soilC"]) for k in ks], 0.25, label="total soil C", color="#2e6f9e", align="edge"); ax[1].bar(np.arange(len(ks)) + 0.5, [abs(win[k]["soilN"]) for k in ks], 0.25, label="total soil N", color="#c46a4a", align="edge")
ax[1].axhline(0.5, color="r", ls=":"); ax[1].set_xticks(np.arange(len(ks)) + 0.375); ax[1].set_xticklabels([k.replace("y", "") for k in ks], fontsize=7, rotation=20); ax[1].set_ylabel("|drift| %/100 yr"); ax[1].set_title("drift by 100-yr window (eq years)", fontsize=9); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig160_r82_f1spin.png", dpi=130); plt.close()
T = L(D2 + "an82trap.json"); W = L(D2 + "an82win.json"); arms = ["F1", "INITA", "B6"]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
x = np.arange(3); never = [T[a]["defA"]["frac_of_annual_RHSOM"] for a in arms]; fro = [T[a]["frozen_layer_months_recon_over_RHSOM"] for a in arms]; seas = [f - n for f, n in zip(fro, never)]
ax[0].bar(x, seas, 0.5, color="#4c9f70", label="seasonally frozen layers (above the max thaw depth)"); ax[0].bar(x, never, 0.5, bottom=seas, color="#8a5a44", label="layers that never thaw in the year (below ALD)")
for i, a in enumerate(arms): ax[0].text(i, fro[i] + 0.015, "%.0f %% of it\nbelow ALD" % (100 * T[a]["defA"]["frac_of_frozen_recon"]), ha="center", fontsize=6)
ax[0].set_xticks(x); ax[0].set_xticklabels(arms); ax[0].set_ylabel("frozen-season share of annual RHSOM"); ax[0].set_ylim(0, 0.8); ax[0].legend(fontsize=6, loc="upper left"); ax[0].set_title("TRAP check: reconstructed frozen-season RHSOM by layer position", fontsize=9)
tn = [W[a]["thaw_season_net_raw_L1_5"] for a in arms]; wn = [W[a]["winter_net_L1_5_if_demand_per_C_equals_thaw"] for a in arms]; mr = [W[a]["winter_net_if_immob_zero_max_release"] for a in arms]
ax[1].bar(x, tn, 0.5, color="#d1a23b", label="thaw-season net_raw L1-5 (as is)"); ax[1].bar(x, wn, 0.5, bottom=tn, color="#4c9f70", label="+ winter net, V1 (demand per C = thaw)"); ax[1].hlines([t + m for t, m in zip(tn, mr)], x - 0.3, x + 0.3, color="k", lw=2, label="+ winter gross, immob 0 (max release bound)")
ax[1].axhline(0.42, color="r", ls="--", label="obs 0.42/0.43"); ax[1].set_xticks(x); ax[1].set_xticklabels(arms); ax[1].set_ylabel("g N m-2 yr-1 (L1-5)"); ax[1].set_ylim(0, 0.95); ax[1].legend(fontsize=6, loc="upper left"); ax[1].set_title("what 'N follows C' might add (illustration, A arms, not a model result)", fontsize=9)
lab = ["Natali Toolik snowpack diffusion\n(1996 Mar/Apr, W2 0.043 gC/d)", "Pedron 14C: 47% x ABCFlux RECO\n(US-ICs Oct-Apr 16.2)", "ABCFlux US-ICs RECO Oct-Apr\n(all heterotrophic; gap-filled, upper bound)", "union A arms RHSOM Oct-Apr (F1/INITA/B6)", "Sep-2026 site run CMT06 RHSOM Oct-Apr"]
lo = [1.3, 0.39 * 16.19, 16.19, 7.45, 11.03]; hi = [1.6, 0.55 * 16.19, 16.19, 8.26, 11.03]
for i, (a, b) in enumerate(zip(lo, hi)): ax[2].plot([a, b], [i, i], "-o", color=["#999", "#2e6f9e", "#c46a4a", "#4c9f70", "#d1a23b"][i], lw=5 if b > a else 0, ms=7)
ax[2].set_yticks(range(5)); ax[2].set_yticklabels(lab, fontsize=7); ax[2].set_xlim(0, 18); ax[2].set_xlabel("gC m-2 month-1, Oct-Apr mean"); ax[2].set_title("winter CO2 bracket for frozen respiration", fontsize=9)
plt.tight_layout(); plt.savefig(F + "hg_t2_fig161_r82_wintern.png", dpi=130); plt.close(); print("ok")
