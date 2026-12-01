#!/usr/bin/env python3
"""§85 item 2 + 4 scorer (read-only): F1 A eq rebuild with bnf_asym 0.15 (chain 1 = N2_T_R85_E_A pr100+eq500 + N2_T_R85_E_B +1310 = 1810 eq years) vs the F1SPIN baseline chain 0 = N2_T_R78_FA (1000) + N2_T_R81_S_FA (500) + N2_T_R82_F_FA (310), bnf_asym 0.6.
Windows (eq years): 901-1000 (baseline's own eq1000 end), 1401-1500, 1711-1810 (F1SPIN window), last 10. Per window: N input (BNF + deposition; deposition is 0 in F1), N lost, gain, gain/input, ORGN/AVLN/VEGNTOT, NPP, drifts (OLS slope x 100 / mean, % per 100 yr), per-year N-budget closure
residual res(t) = dS - (NINPUT - NLOST) with S = ORGN + AVLN + VEGNTOT (mean, max |.|), L1 layer-count test and L2 gate (|soil C drift| <= 0.5, |soil N drift| <= 0.5) as an82f/an84b.
Net N mineralisation (bageq_layer.csv, il < 5 = L1-5 incl. the moss layer as an84r, g N m-2 yr-1): chain 1 last 100 yr of segment B (stage years 1210-1309), baseline probe N2_T_R85_E_BL stage years 5-24 (eq 1505-1524 of the F1SPIN chain); raw = pre-rescale (primary for legacy runs), post = integrated.
usage: an85e.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"
C0 = ["N2_T_R78_FA", "N2_T_R81_S_FA", "N2_T_R82_F_FA"]; C1 = ["N2_T_R85_E_A", "N2_T_R85_E_B"]
def drift(x): t = np.arange(len(x)); return float(100 * np.polyfit(t, x, 1)[0] * 100 / np.mean(x))
def load(CH):
    f = lambda v: np.concatenate([np.nan_to_num(np.asarray(m.ysum(s, v, "eq"), dtype=float)) for s in CH])
    V = {k: f(k) for k in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT", "DEADN", "DWDN", "MINEC", "SHLWC", "DEEPC")}
    try: V["NPP"] = f("NPP")
    except Exception as e: V["NPP"] = None
    dz = np.concatenate([m.rd(s, "LAYERDZ", "yearly", "eq") for s in CH]); V["cnt"] = np.sum(np.isfinite(dz) & (dz > 0), axis=1); return V
mode = lambda x: int(np.bincount(x).argmax())
def win(V, a, b):
    sl = slice(a, b); C = V["MINEC"] + V["SHLWC"] + V["DEEPC"]; N = V["ORGN"] + V["AVLN"]; c = V["cnt"][sl]; L1 = mode(c[:20]) == mode(c[-20:]); dC, dN = drift(C[sl]), drift(N[sl])
    inp, lost = V["NINPUT"], V["NLOST"]; gain = float((inp - lost)[sl].mean()); Sx = V["ORGN"] + V["AVLN"] + V["VEGNTOT"]; res = (Sx[1:] - Sx[:-1]) - (inp - lost)[1:]; rs = res[max(a - 1, 0):b - 1]
    return dict(years=[a + 1, b], NINPUT=float(inp[sl].mean()), NLOST=float(lost[sl].mean()), gain=gain, gain_over_input=gain / float(inp[sl].mean()), ORGN=float(V["ORGN"][sl].mean()), AVLN=float(V["AVLN"][sl].mean()), VEGNTOT=float(V["VEGNTOT"][sl].mean()),
                NPP=(float(V["NPP"][sl].mean()) if V["NPP"] is not None else None), soilC=dC, soilN=dN, ORGN_drift=drift(V["ORGN"][sl]), MINEC=drift(V["MINEC"][sl]), AVLN_drift=drift(V["AVLN"][sl]), VEGNTOT_drift=drift(V["VEGNTOT"][sl]),
                closure_mean_res=float(rs.mean()), closure_max_abs_res=float(np.abs(rs).max()), L1=bool(L1), L2_C=bool(abs(dC) <= 0.5), L2_N=bool(abs(dN) <= 0.5), gate="pass" if (L1 and abs(dC) <= 0.5 and abs(dN) <= 0.5) else "FAIL")
R = {}; W = {"y901-1000": (900, 1000), "y1401-1500": (1400, 1500), "y1711-1810": (1710, 1810), "y1801-1810": (1800, 1810), "y1-100": (0, 100), "y101-200": (100, 200)}
for k, CH in (("baseline_F1SPIN", C0), ("bnf0.15_rebuild", C1)):
    V = load(CH); n = len(V["NINPUT"]); assert n == 1810, n; R[k] = {w: win(V, a, b) for w, (a, b) in W.items()}
    R[k]["series"] = {v: [round(float(x), 5) for x in V[v][::10]] for v in ("NINPUT", "NLOST", "ORGN", "AVLN", "VEGNTOT")}
    if V["NPP"] is not None: R[k]["series"]["NPP"] = [round(float(x), 4) for x in V["NPP"][::10]]
    R[k]["series"]["soilC"] = [round(float(x), 2) for x in (V["MINEC"] + V["SHLWC"] + V["DEEPC"])[::10]]
MN = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
def net(site, y0, y1):
    d = pd.read_csv(S / site / "output/bageq_layer.csv"); d = d[(d.yr >= y0) & (d.yr <= y1)]; ny = y1 - y0 + 1
    a = d[np.abs(d.net_raw) > 1e-9].copy(); a["ratio"] = a.net_post / a.net_raw
    cl = np.full(len(a), "same", dtype=object); r = a.ratio.values; cl[r > 1 + 1e-6] = "up"; cl[(r < 1 - 1e-6) & (r > 0)] = "down"; cl[r < 0] = "flipped"; cl[a.net_post.values == 0] = "zeroed"; a["cls"] = cl
    L5 = d[d.il < 5]; o = dict(years=[int(y0), int(y1)], layer_months_with_flux=int(len(a)), classes={k: int(v) for k, v in a.groupby("cls").size().items()},
        all_layers=dict(net_raw=float(d.net_raw.sum() / ny), net_post=float(d.net_post.sum() / ny)), L1_5=dict(net_raw=float(L5.net_raw.sum() / ny), net_post=float(L5.net_post.sum() / ny)),
        by_month_L1_5={MN[mm]: [round(float(L5[L5.m == mm].net_raw.sum() / ny), 5), round(float(L5[L5.m == mm].net_post.sum() / ny), 5)] for mm in range(12)},
        shoulder_changed=[int((a[a.m.isin([3, 4, 8, 9])].cls != "same").sum()), int(len(a[a.m.isin([3, 4, 8, 9])]))],
        oct_nov_dec_zeroed=int(((a.cls == "zeroed") & a.m.isin([9, 10, 11])).sum()), blackhole_months=int(d[d.il == 0].blackhole.sum()))
    ann = d[d.il < 5].groupby("yr")[["net_raw", "net_post"]].sum(); o["L1_5_by_year_raw"] = [round(float(x), 4) for x in ann.net_raw.values[::10]]; return o
R["netmin"] = {"bnf0.15_rebuild_B_y1210-1309": net("N2_T_R85_E_B", 1210, 1309), "baseline_probe_BL_y5-24": net("N2_T_R85_E_BL", 5, 24)}
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k in ("baseline_F1SPIN", "bnf0.15_rebuild"):
    print(k)
    for w in ("y901-1000", "y1401-1500", "y1711-1810"):
        v = R[k][w]; print(" ", w, "in %.4f lost %.4f gain %.4f g/in %.3f ORGN %.1f (drift %.3f) AVLN %.3f VEGN %.3f NPP %s | soilC %.3f soilN %.3f | closure mean %.2e max %.2e | L1 %s L2C %s L2N %s %s" % (v["NINPUT"], v["NLOST"], v["gain"], v["gain_over_input"], v["ORGN"], v["ORGN_drift"], v["AVLN"], v["VEGNTOT"], ("%.1f" % v["NPP"]) if v["NPP"] is not None else None, v["soilC"], v["soilN"], v["closure_mean_res"], v["closure_max_abs_res"], v["L1"], v["L2_C"], v["L2_N"], v["gate"]))
for k, v in R["netmin"].items(): print(k, "L1-5 raw %.4f post %.4f | all raw %.4f post %.4f | classes %s | shoulder %s | OND zeroed %d | blackhole %d" % (v["L1_5"]["net_raw"], v["L1_5"]["net_post"], v["all_layers"]["net_raw"], v["all_layers"]["net_post"], v["classes"], v["shoulder_changed"], v["oct_nov_dec_zeroed"], v["blackhole_months"]))
