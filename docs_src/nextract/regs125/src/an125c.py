# §125: lever comparison on existing 300-yr chains (RI, REF, C45, C46), spare donor N, AVLN in L4-L6, N delivery windows (existing output; analysis only)
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
CH = {"RI": ["N2_T_R113_S_RIc", "N2_T_R113_E_RIcx"], "REF": ["N2_T_R111_X_REF200", "N2_T_R112_X_REF300"], "C45": ["N2_T_R113_S_C45", "N2_T_R113_E_C45x"], "C46": ["N2_T_R114_S_C46", "N2_T_R114_E_C46x"]}
def rd(s, v):
    a = np.ma.filled(nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:].astype(float), np.nan); a[np.abs(a) > 1e20] = np.nan; a[a < -9000] = np.nan
    return a[:, :, 0, 0] if a.ndim == 4 else a[:, 0, 0]
out = {}
for arm, ss in CH.items():
    C = np.concatenate([sum(np.nan_to_num(rd(s, v)) for v in ("SOMRAWC", "SOMA", "SOMPR", "SOMCR")) for s in ss]); N = np.concatenate([rd(s, "ORGN") for s in ss]); A = np.concatenate([rd(s, "AVLN") for s in ss])
    print(arm, C.shape)
    w = slice(290, 300); r = {}
    for nm, ii in (("L1-3", [1, 2, 3]), ("L4-6", [4, 5, 6]), ("L7-9", [7, 8, 9])):
        c = np.nanmean(C[w][:, ii].sum(1)); n = np.nanmean(N[w][:, ii].sum(1)); r[nm] = dict(C=float(c), N=float(n), CN=float(c / n))
    r["L4-6_layers_CN_y291_300"] = [float(np.nanmean(C[w, i] / N[w, i])) for i in (4, 5, 6)]
    r["AVLN_L4-6_g_y201_300"] = [float(np.nanmean(A[200:300, i])) for i in (4, 5, 6)]; r["AVLN_L1-3_g"] = [float(np.nanmean(A[200:300, i])) for i in (1, 2, 3)]; r["AVLN_L0"] = float(np.nanmean(A[200:300, 0]))
    nz = lambda a, b: float(np.nanmean(N[a:b][:, [4, 5, 6]].sum(1)))
    r["N_L4-6_by_window"] = {k: nz(*v) for k, v in {"y1-10": (0, 10), "y46-55": (45, 55), "y96-105": (95, 105), "y196-205": (195, 205), "y291-300": (290, 300)}.items()}
    out[arm] = r
    print(" ", {k: ({a: round(b, 1) for a, b in v.items()} if isinstance(v, dict) and "C" in v else v) for k, v in r.items() if k in ("L1-3", "L4-6", "L7-9")})
    print("  L4-6 layer CN y291-300:", np.round(r["L4-6_layers_CN_y291_300"], 1), " AVLN L4-6 (g):", np.round(r["AVLN_L4-6_g_y201_300"], 5), " AVLN L1-3:", np.round(r["AVLN_L1-3_g"], 4), " L0", round(r["AVLN_L0"], 4))
    print("  N L4-6 g by window:", {k: round(v, 1) for k, v in r["N_L4-6_by_window"].items()})
# delivery rate of N to L4-6 (RI - REF) and spare donor N in L1-3 at the 79 band edge
NR = out["RI"]["N_L4-6_by_window"]; N0 = out["REF"]["N_L4-6_by_window"]; ks = list(NR); d = [NR[k] - N0[k] for k in ks]; yrs = [5, 50, 100, 200, 295]
rates = [(d[i + 1] - d[i]) / (yrs[i + 1] - yrs[i]) for i in range(len(d) - 1)]; print("RI-REF N in L4-6:", [round(x, 1) for x in d], "rate g/yr per interval:", [round(x, 3) for x in rates]); out["RI_minus_REF_N_L4_6"] = dict(N=d, rate=rates)
c13 = out["RI"]["L1-3"]; spare79 = c13["N"] - c13["C"] / 79; print("L1-3 RI C %.0f N %.1f; N needed at C:N 79 = %.1f; spare donor N = %.1f g" % (c13["C"], c13["N"], c13["C"] / 79, spare79)); out["spare_donor_N_L1_3_at79"] = spare79
c46 = out["RI"]["L4-6"]; need = c46["C"] / 21 - c46["N"]; print("RI L4-6 N shortfall to 21: %.0f g; vs re-init pulse 86.3 (x%.1f); vs RI net column gain 0.108/yr (%.0f yr); vs full input 0.6/yr (%.0f yr); vs spare donor %.1f (x%.0f)" % (need, need / 86.3, need / 0.108, need / 0.6, spare79, need / spare79)); out["L4_6_shortfall_21"] = need
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
