#!/usr/bin/env python3
"""Section 74 ROOTTF per-layer uptake diagnostic (DIAGP0 CSV of the pr100+eq40 runs, years 20-39 means): annual N extraction by layer (nextract), the part taken through the ROOTTF gate (nextract_rtf), AVLN and liquid of the gated layers, thawed fraction."""
import numpy as np, os, json, csv
S = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
out = {}
for k in ("A1", "A05", "A20"):
    p = S + f"N2_T_RTF_PQ_{k}/output/diag_layer_nstate.csv"; rows = list(csv.DictReader(open(p)))
    yr = np.array([int(r["yr"]) for r in rows]); il = np.array([int(r["il"]) for r in rows]); g = lambda c: np.array([float(r[c]) for r in rows])
    nex, nexo, nexr, avln, liq, fth, fr, ts = g("nextract"), g("nextract_org"), g("nextract_rtf"), g("avln"), g("liq"), g("fthaw"), g("froot"), g("ts")
    for lab, (a, b) in (("y0-39", (0, 40)), ("y20-39", (20, 40))):
        m = (yr >= a) & (yr < b); ny = b - a; nl = il.max() + 1
        lay = lambda x: [float(x[m & (il == i)].sum() / ny) for i in range(nl)]
        lay_mean = lambda x: [float(x[m & (il == i)].mean()) for i in range(nl)]
        out.setdefault(k, {})[lab] = dict(nextract_by_layer=lay(nex), nextract_org_by_layer=lay(nexo), nextract_rtf_by_layer=lay(nexr), total=float(nex[m].sum() / ny), total_org=float(nexo[m].sum() / ny), total_rtf=float(nexr[m].sum() / ny),
                                          avln_mean=lay_mean(avln), liq_mean=lay_mean(liq), froot=lay_mean(fr), fthaw_mean=lay_mean(fth), ts_mean=lay_mean(ts), rtf_gate_months_by_layer=[int(((nexr > 0) & m & (il == i)).sum()) for i in range(nl)])
json.dump(out, open(os.path.expanduser("~/tem-dev/hg_t2/dataN2/pl74.json"), "w"), indent=1)
np.set_printoptions(linewidth=220, precision=4, suppress=True)
for k, v in out.items():
    d = v["y20-39"]; print("==", k, "years 20-39: extraction total %.4f (organic %.4f, inorganic %.4f), via ROOTTF gate %.4f g N m-2 yr-1" % (d["total"], d["total_org"], d["total"] - d["total_org"], d["total_rtf"]))
    print("  nextract by layer", np.round(d["nextract_by_layer"][:13], 4)); print("  rtf by layer    ", np.round(d["nextract_rtf_by_layer"][:13], 4)); print("  froot           ", np.round(d["froot"][:13], 3)); print("  avln mean       ", np.round(d["avln_mean"][:13], 3)); print("  liq mean        ", np.round(d["liq_mean"][:13], 1)); print("  gate months     ", d["rtf_gate_months_by_layer"][:13])
