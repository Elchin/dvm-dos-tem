#!/usr/bin/env python3
"""CONSERVE2 (section 45) analysis, read-only on outputs: K3P2 n_safetynet_conserve 2 (N2_T_CS2_K3P2) vs level 1
(section 42 N2_T_NG_K3P2; section 44 N2_T_VL2_K3P2 is bit-identical to it). Annual N closure etc. via the section 42
functions (src/norg/an_ng.py, executed up to its driver), monthly NSBS soil-step residual, approximate annual C
closure d(VEGC+SHLWC+DEEPC+MINEC) - (NPP - RHSOM) (woody debris C and its RH are not in the outputs).
-> dataN2/an_cs2.json + printed table."""
import json
from pathlib import Path
import numpy as np
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
src = (T / "src/norg/an_ng.py").read_text(); exec(src[:src.index("\nR = {")])
C = "yr m nsl0 nsl1 S0 Yc2y Y0 Y1 Sy2c S1 ltr ain oin alost olost rtx rtxo ev imb0 imbmean imbmax".split()
def nsbs(f):
    a = np.loadtxt(f, usecols=range(1, 22)); s = dict(zip(C, a.T))
    s["res"] = (s["Y1"] - s["Y0"]) - (s["ltr"] + s["ain"] + s["oin"] - s["alost"] - s["olost"] - s["rtx"] - s["rtxo"]); return s
def cclos(d):
    g = lambda v: rd(d, v, "sp"); st = g("VEGC") + g("SHLWC") + g("DEEPC") + g("MINEC")
    return np.diff(st) - (g("NPP") - g("RHSOM"))[1:]
O = {}
for k, run, nf in (("L2", "N2_T_CS2_K3P2", "nsbs_CS2_K3P2.txt"), ("L1_s42", "N2_T_NG_K3P2", "nsbs_VL2_K3P2.txt")):
    d = S2 / run; o = full(d, "sp"); s = nsbs(T / "dataN2" / nf); r = np.array(o["Nres_series"]); c = cclos(d)
    i = np.where((s["yr"] == 196) & (s["m"] == 9))[0][0]; j = np.where((s["yr"] == 195) & (s["m"] == 9))[0][0]
    O[k] = dict(run=run, Nres_mean_all=float(r.mean()), Nres_absmax_all=float(np.abs(r).max()), Nres_absmax_yr=int(np.abs(r).argmax()) + 1,
                Nres_yr197=float(r[195]), Nres_last50_mean=o["Nres_mean"] if False else float(r[-50:].mean()), Nres_last50_absmax=float(np.abs(r[-50:]).max()),
                Nres_cum=float(r.sum()), oct197_res=float(s["res"][i]), oct197_ev=int(s["ev"][i]), oct196_res=float(s["res"][j]), oct196_ev=int(s["ev"][j]),
                month_absres_max=float(np.abs(s["res"]).max()), month_absres_p99=float(np.percentile(np.abs(s["res"]), 99)),
                ev_total=int(s["ev"].sum()), ev_median=float(np.median(s["ev"])), ev_max=int(s["ev"].max()), imb_absmax=float(np.abs(s["imbmax"]).max()),
                veg_giveups=o.get("veg_giveups"), soil_giveups=o.get("soil_giveups"), NPP=o["NPP"], uptake=o.get("uptake"), NUPTAKEORG=o.get("NUPTAKEORG"),
                NUPTAKEST=o.get("NUPTAKEST"), NUPTAKELAB=o.get("NUPTAKELAB"), NETNMIN=o["NETNMIN"], ORGN_end=o["ORGN_end"], AVLN_end=o["AVLN_end"],
                VEGNTOT_end=o["VEGNTOT_end"], VEGC_end=o["VEGC_end"], org_share_gram=o.get("org_share_gram"), norg_cum_pft=o.get("norg_cum_pft"),
                Cres_mean=float(c.mean()), Cres_absmax=float(np.abs(c).max()), Cres_yr197=float(c[195]), Cres_last50_mean=float(c[-50:].mean()),
                Nres_series=r.tolist(), Cres_series=c.tolist(), mres=s["res"].tolist(), mev=s["ev"].tolist())
(T / "dataN2/an_cs2.json").write_text(json.dumps(O) + "\n")
skip = ("Nres_series", "Cres_series", "mres", "mev")
for kk in O["L2"]:
    if kk in skip: continue
    print(f"{kk:20s} L2={O['L2'][kk]}  L1(s42)={O['L1_s42'][kk]}")
