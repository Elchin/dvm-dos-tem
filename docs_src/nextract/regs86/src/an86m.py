#!/usr/bin/env python3
"""§86 item 3 scorer (read-only): scored n_rescale_mode 1 F1 eq rebuild N2_T_R86_M_A (pr100 + eq1000, bnf_asym 0.6 as written) vs the F1SPIN baseline chain (N2_T_R78_FA eq1000, legacy rescale, same BNF), same eq years.
Locked rule (sec85 2b / sec86 item 0): mode-1 runs score the model output directly (net = the output) with net_raw beside it; legacy baseline = net_raw primary with post beside; target 0.42 g N m-2 yr-1 (L1-5 = il < 5, annual).
Gate + closure block per window (gate85.py: drift gate, gain, gain/NINPUT, accumulation, closure residual). Net min: M bageq stage years 900-999 (= eq years 901-1000); baseline probe N2_T_R85_E_BL years 5-24 (legacy, from the S_FA restart, eq yr 1505-1524).
usage: an86m.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"
C0 = ["N2_T_R78_FA"]; C1 = ["N2_T_R86_M_A"]; W = {"y1-100": (1, 100), "y101-200": (101, 200), "y401-500": (401, 500), "y801-900": (801, 900), "y901-1000": (901, 1000)}
R = {}
for k, CH in (("baseline_F1SPIN_legacy", C0), ("mode1_BNF0.6", C1)):
    V = g.load(CH); assert len(V["NINPUT"]) >= 1000, len(V["NINPUT"]); V["NPP"] = np.nan_to_num(np.asarray(m.ysum(CH[0], "NPP", "eq"), dtype=float))
    R[k] = {w: dict(g.gate(V, a, b), NPP=float(V["NPP"][a - 1:b].mean()), AVLN=float(V["AVLN"][a - 1:b].mean()), ORGN=float(V["ORGN"][a - 1:b].mean()), VEGNTOT=float(V["VEGNTOT"][a - 1:b].mean()), ORGN_drift=g.drift(V["ORGN"][a - 1:b])) for w, (a, b) in W.items()}
    R[k]["series"] = {v: [round(float(x), 5) for x in V[v][:1000:10]] for v in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT", "NPP")}
MN = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
def net(site, y0, y1):
    d = pd.read_csv(S / site / "output/bageq_layer.csv"); d = d[(d.yr >= y0) & (d.yr <= y1)]; ny = y1 - y0 + 1
    a = d[np.abs(d.net_raw) > 1e-9].copy(); a["ratio"] = a.net_post / a.net_raw
    cl = np.full(len(a), "same", dtype=object); r = a.ratio.values; cl[r > 1 + 1e-6] = "up"; cl[(r < 1 - 1e-6) & (r > 0)] = "down"; cl[r < 0] = "flipped"; cl[a.net_post.values == 0] = "zeroed"; a["cls"] = cl
    L5 = d[d.il < 5]; o = dict(years=[int(y0), int(y1)], layer_months_with_flux=int(len(a)), classes={k: int(v) for k, v in a.groupby("cls").size().items()},
        all_layers=dict(net_raw=float(d.net_raw.sum() / ny), net_post=float(d.net_post.sum() / ny)), L1_5=dict(net_raw=float(L5.net_raw.sum() / ny), net_post=float(L5.net_post.sum() / ny)),
        by_month_L1_5={MN[mm]: [round(float(L5[L5.m == mm].net_raw.sum() / ny), 5), round(float(L5[L5.m == mm].net_post.sum() / ny), 5)] for mm in range(12)}, blackhole_months=int(d[d.il == 0].blackhole.sum()))
    ann = d[d.il < 5].groupby("yr")[["net_raw", "net_post"]].sum(); o["L1_5_by_year_raw"] = [round(float(x), 4) for x in ann.net_raw.values[::10]]; o["L1_5_by_year_post"] = [round(float(x), 4) for x in ann.net_post.values[::10]]; return o
R["netmin"] = {"mode1_BNF0.6_M_y900-999": net("N2_T_R86_M_A", 900, 999), "baseline_probe_BL_y5-24": net("N2_T_R85_E_BL", 5, 24)}
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k in ("baseline_F1SPIN_legacy", "mode1_BNF0.6"):
    print(k)
    for w in W:
        v = R[k][w]; print(" ", w, "in %.4f lost %.4f gain %.4f g/in %.3f accum %.4f res mean %.1e max %.1e | NPP %.1f AVLN %.3f VEGN %.3f | soilC %.3f soilN %.3f ORGNd %.3f L1 %s | drift %s closure %s" % (v["NINPUT"], v["NLOST"], v["gain"], v["gain_over_input"], v["accum_dSdt"], v["residual_mean"], v["residual_max_abs"], v["NPP"], v["AVLN"], v["VEGNTOT"], v["soilC_drift"], v["soilN_drift"], v["ORGN_drift"], v["L1"], v["drift_gate"], v["closure"]))
for k, v in R["netmin"].items(): print(k, "L1-5 raw %.4f post %.4f | all raw %.4f post %.4f | classes %s | blackhole %d" % (v["L1_5"]["net_raw"], v["L1_5"]["net_post"], v["all_layers"]["net_raw"], v["all_layers"]["net_post"], v["classes"], v["blackhole_months"]))
