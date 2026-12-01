import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/")
def g(site, v, stage="sp"):
    d = Dataset(T + f"sites2/{site}/output/{v}_yearly_{stage}.nc"); a = np.array(d.variables[v][:], dtype=float)[..., 0, 0]; a[a < -1e30] = np.nan; return a
arms = [("F1","N2_T_RBLD_S1"),("F0","N2_T_RBLD_S0"),("B1","N2_T_GRID_B1S"),("B2","N2_T_GRID_B2S"),("B4","N2_T_GRID_B4S"),("B5","N2_T_GRID_B5S"),("B6","N2_T_GRID_B6S"),("B7","N2_T_GRID_B7S"),("B8","N2_T_GRID_B8S")]
a67 = json.load(open(os.path.expanduser("~/tem-dev/nextract/wt/docs_src/nextract/cncheck/data/an67a.json")))["realised"]
R = {}
for k, s in arms:
    raw = g(s, "SOMRAWC"); O = g(s, "ORGN"); C = sum(g(s, v) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR"))
    w = slice(150, 200)
    rw = np.nanmean(raw[w], 0); Om = np.nanmean(O[w], 0); Cm = np.nanmean(C[w], 0)
    ok = Om > 0.01
    n_raw = (rw[ok] * Om[ok] / Cm[ok]).sum()          # N pro rata to C: the model has no separate raw-N pool
    cn_raw = rw[ok].sum() / n_raw
    cn_l13 = Cm[1:4].sum() / Om[1:4].sum()
    rawfrac_l13 = rw[1:4].sum() / Cm[1:4].sum()
    # litterfall C:N input (all PFTs)
    ra = a67.get(k, {})
    lc = sum(v["litC"] for v in ra.values() if isinstance(v, dict) and "litC" in v); ln = sum(v["litN"] for v in ra.values() if isinstance(v, dict) and "litN" in v)
    R[k] = dict(rawC_total=float(rw.sum()), rawC_L1_3=float(rw[1:4].sum()), cn_raw_prorata=float(cn_raw), cn_layers1_3_total=float(cn_l13), rawfrac_L1_3=float(rawfrac_l13),
                litC=lc, litN=ln, cn_fresh_input=(lc / ln if ln else None), raw_layers=[float(x) for x in rw[:6]], cn_layers=[float(Cm[i] / Om[i]) for i in range(1, 6)])
    print(f"{k:3s} rawC {rw.sum():6.0f} (L1-3 {rw[1:4].sum():5.0f}; {100*rawfrac_l13:4.1f}% of L1-3 C) | raw-pool C:N (N pro rata) {cn_raw:5.1f} | L1-3 total C:N {cn_l13:5.1f} | fresh litterfall C:N {lc/ln if ln else float('nan'):5.1f} (litC {lc:.0f} litN {ln:.2f}) | layer C:N 1-5 " + " ".join(f"{x:5.1f}" for x in R[k]['cn_layers']))
json.dump(R, open(T + "dataN2/an68b.json", "w"), indent=1)
