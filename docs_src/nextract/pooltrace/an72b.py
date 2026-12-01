#!/usr/bin/env python3
"""Section 72 INITM (INITA + nimmob_thawshare 1): layer C:N (deep / shallow) over eq, AVLN by class, layer-count gate, uptake split. F1 = RBLD_F1/RBLD_S1, P1 = INITM_P1/INITM_P1S. -> dataN2/an72b.json"""
import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
def g(site, v, st):
    d = Dataset(T + f"{site}/output/{v}_yearly_{st}.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
R = {}
for k, eq, sp in (("F1", "N2_T_RBLD_F1", "N2_T_RBLD_S1"), ("M1", "N2_T_INITM_P1", "N2_T_INITM_P1S")):
    O = g(eq, "ORGN", "eq"); C = sum(g(eq, v, "eq") for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")); A = g(eq, "AVLN", "eq"); nl = (O > 0.01).sum(1)
    def cn(y0, y1):
        o = np.nanmean(O[y0:y1], 0); c = np.nanmean(C[y0:y1], 0); n15 = nl[y0:y1].mean() > 14.5
        deep = (c[4] + c[5]) / (o[4] + o[5]) if n15 else c[4] / o[4]
        return dict(deep=float(deep), shallow=float((c[1:4]).sum() / o[1:4].sum()), l1=float(c[1] / o[1]), l2=float(c[2] / o[2]), l3=float(c[3] / o[3]), mineral_6_9=float(c[6:10].sum() / o[6:10].sum()), layers=[float(c[i] / o[i]) for i in range(1, 10)], ORGN=float(o.sum()), nl=float(nl[y0:y1].mean()))
    ts = {str(y): cn(y, y + 1) if y < 1000 else None for y in (0, 1, 5, 10, 25, 50, 100, 200, 300, 500, 700, 900, 999)}
    ts = {a: {"deep": b["deep"], "shallow": b["shallow"], "nl": b["nl"]} for a, b in ts.items() if b}
    ch = np.flatnonzero(np.diff(nl) != 0) + 1; last = int(ch[-1]) if len(ch) else -1
    top = lambda n: 8 if n >= 15 else 7
    def avln(Aa, Oa, y0, y1):
        out = []
        for y in range(y0, y1):
            a = np.nan_to_num(Aa[y]); t_ = top((Oa[y] > 0.01).sum()); out.append((a.sum(), a[0], a[1:t_ + 1].sum(), a[t_ + 1:].sum()))
        m = np.mean(out, 0); return dict(total=float(m[0]), L0=float(m[1]), rooted_soil=float(m[2]), unrooted=float(m[3]))
    Osp = g(sp, "ORGN", "sp"); Asp = g(sp, "AVLN", "sp")
    R[k] = dict(cn_eq_end=cn(900, 1000), cn_eq_y0=cn(0, 1), cn_series=ts, layer_switches_y900_999=int((ch >= 900).sum()), last_switch=last, gate_no_switch_last100=bool(last < 900), nl_y999=int(nl[999]),
                avln_eq=avln(A, O, 950, 1000), avln_sp=avln(Asp, Osp, 150, 200), deep_cn_drift=dict(y0=ts["0"]["deep"], y100=ts["100"]["deep"], y500=ts["500"]["deep"], y999=ts["999"]["deep"]))
    print(k, "deep C:N series", {a: round(b["deep"], 1) for a, b in ts.items()}); print(k, "shallow", {a: round(b["shallow"], 1) for a, b in ts.items()}); print(k, "nl", {a: b["nl"] for a, b in ts.items()})
    print(k, "eq end layers 1-9 C:N", [round(x, 1) for x in R[k]["cn_eq_end"]["layers"]], "deep", round(R[k]["cn_eq_end"]["deep"], 1), "shallow", round(R[k]["cn_eq_end"]["shallow"], 1), "ORGN", round(R[k]["cn_eq_end"]["ORGN"]), "| gate no switch last 100:", R[k]["gate_no_switch_last100"], "last switch", last)
    print(k, "AVLN eq", R[k]["avln_eq"], "sp", R[k]["avln_sp"])
json.dump(R, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/an72b.json"), "w"), indent=1)
