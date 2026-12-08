# §127: record-config (CK = N2_T_R89_C_K, fresh pr100+eq) per-layer C, N, C:N at pr end (eq start) and eq end, from its restarts; mineral C profile; N added by a mineral-only start (analysis only)
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
H = Path.home(); S = H / "tem-dev/hg_t2/sites2"
def rs(p):
    d = nc.Dataset(p); g = lambda v: np.array(np.ma.filled(d[v][:].astype(float), np.nan), float)[0, 0]
    C = g("rawc") + g("soma") + g("sompr") + g("somcr"); N = g("orgn"); T = g("TYPEsoil"); Z = g("DZsoil"); A = g("avln")
    for a in (C, N, Z, A): a[(a < -9000) | (np.abs(a) > 1e20)] = np.nan
    top = np.concatenate([[0], np.nancumsum(np.nan_to_num(Z))[:-1]]); return dict(C=C, N=N, T=T, Z=Z, top=top, A=A)
out = {}
for tag, s in (("CK", "N2_T_R89_C_K"), ("F1", "N2_T_RBLD_F1"), ("INITA", "N2_T_INITA_P1")):
    pr = rs(S / s / "output/restart-pr.nc"); eq = rs(S / s / "output/restart-eq.nc"); r = {}
    for nm, x in (("pr", pr), ("eq", eq)):
        n = int(np.sum(np.nan_to_num(x["T"], nan=-1) >= 0)); mi = [i for i in range(n) if x["T"][i] == 3]; og = [i for i in range(n) if 0 < x["T"][i] <= 2]
        r[nm] = dict(nlay=n, types=x["T"][:n].astype(int).tolist(), top=np.round(x["top"][:n], 3).tolist(), C=np.round(x["C"][:n], 1).tolist(), N=np.round(x["N"][:n], 2).tolist(), CN=np.round(x["C"][:n] / x["N"][:n], 1).tolist(),
                     C_min=float(np.nansum(x["C"][mi])), N_min=float(np.nansum(x["N"][mi])), C_org=float(np.nansum(x["C"][og])), N_org=float(np.nansum(x["N"][og])), first_min=mi[:3], CN_first3=[round(float(x["C"][i] / x["N"][i]), 1) for i in mi[:3]], C_first3=[round(float(x["C"][i]), 0) for i in mi[:3]], AVLN_tot=float(np.nansum(x["A"][:n])), depth_bottom=float(x["top"][n - 1] + x["Z"][n - 1]))
    out[tag] = r
    for nm in ("pr", "eq"):
        q = r[nm]; print(tag, nm, "nlay", q["nlay"], "bottom %.2f m" % q["depth_bottom"], "types", q["types"][:10], "| C_min %.0f N_min %.0f (C:N %.1f) C_org %.0f N_org %.1f (C:N %.1f) | first3 mineral idx %s C:N %s C %s | AVLN %.3f" % (q["C_min"], q["N_min"], q["C_min"] / q["N_min"], q["C_org"], q["N_org"], q["C_org"] / q["N_org"], q["first_min"], q["CN_first3"], q["C_first3"], q["AVLN_tot"]))
        print("    CN by layer:", q["CN"][:14]); print("    top:", q["top"][:14])
# N added by a mineral-only start at cn_min_init X, relative to the current uniform start (uses CK eq-start = pr-end mineral C and N)
q = out["CK"]["pr"]; add = {}
for X in (20, 22, 24.6, 26, 27, 28, 29, 30, 31, 33):
    add[str(X)] = dict(N_min_new=q["C_min"] / X, added=q["C_min"] / X - q["N_min"], first_layer_added=q["C_first3"][0] / X - q["C_first3"][0] / q["CN_first3"][0], first3_added=sum(c / X for c in q["C_first3"]) - sum(c / cn for c, cn in zip(q["C_first3"], q["CN_first3"])))
out["added_N_CK_pr"] = add
print("added N (CK pr mineral C %.0f, N %.0f):" % (q["C_min"], q["N_min"]), {k: (round(v["added"]), round(v["first3_added"], 1)) for k, v in add.items()})
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
