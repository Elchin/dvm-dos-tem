# §128d: C:N of the first three mineral layers over eq from MINEC_yearly_eq (if it matches restart C) + ORGN_yearly_eq; for R79_IA (low start), K, M_A, FA. Read-only.
import json, sys, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
def g(p, v):
    d = nc.Dataset(p); return np.array(np.ma.filled(d[v][:].astype(float), np.nan), float), d[v].dimensions
def rs(p):
    d = nc.Dataset(p); q = lambda v: np.array(np.ma.filled(d[v][:].astype(float), np.nan), float)[0, 0]
    return q("rawc") + q("soma") + q("sompr") + q("somcr"), q("orgn"), np.nan_to_num(q("TYPEsoil"), nan=-1)
out = {}
for tag, s in (("R79_IA", "N2_T_R79_IA"), ("R86_M_A", "N2_T_R86_M_A"), ("R78_FA", "N2_T_R78_FA"), ("R89_C_K", "N2_T_R89_C_K")):
    o = S / s / "output"; MC, dims = g(o / "MINEC_yearly_eq.nc", "MINEC"); N, _ = g(o / "ORGN_yearly_eq.nc", "ORGN"); T, _ = g(o / "LAYERTYPE_yearly_eq.nc", "LAYERTYPE")
    MC = MC.reshape(MC.shape[0], -1)[:, 0]; N = N[:, :, 0, 0]; T = np.nan_to_num(T[:, :, 0, 0], nan=-1); ny = N.shape[0]
    Cp, Np, Tp = rs(o / "restart-pr.nc"); mip = [i for i in range(len(Tp)) if Tp[i] == 3]; Ce, Ne, Te = rs(o / "restart-eq.nc"); mie = [i for i in range(len(Te)) if Te[i] == 3]
    C3s, C3e = float(np.nansum(Cp[mip[:3]])), float(np.nansum(Ce[mie[:3]])); Cts, Cte = float(np.nansum(Cp[mip])), float(np.nansum(Ce[mie]))
    print(s, "MINEC dims", dims, "MINEC y1 %.0f yN %.0f | restart mineral C pr %.0f eq %.0f | C3 pr %.0f eq %.0f ratio %.3f vs column ratio %.3f" % (MC[0], MC[-1], Cts, Cte, C3s, C3e, C3e / C3s, Cte / Cts))
    tr = {}
    for y in (1, 50, 100, 250, 300, 400, 500, 700, 1000, 1500, 2000):
        if y > ny: continue
        m3 = [i for i in range(N.shape[1]) if T[y - 1, i] == 3][:3]; n = float(np.nansum(N[y - 1, m3]))
        # proxy: C3(y) = C3_start * (MINEC(y)/MINEC(1)) rescaled so that y=ny matches the restart C3 (linear in the column ratio with a one-parameter exponent)
        r = MC[y - 1] / MC[0]; rN = MC[-1] / MC[0]; k = np.log(C3e / C3s) / np.log(rN) if rN < 1 else 1.0; c = C3s * r ** k
        tr[y] = dict(C3_proxy=round(c), N3=round(n, 1), CN3_proxy=round(c / n, 2))
    out[tag] = tr; print("  CN3 proxy", {y: v["CN3_proxy"] for y, v in tr.items()})
json.dump(out, open(sys.argv[1], "w"), indent=1)
