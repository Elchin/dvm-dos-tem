#!/usr/bin/env python3
"""Section 67 (1b): litter C:N and N resorption audit by PFT. Read-only on sp200 yearly outputs (years 150-199) of F1 (N2_T_RBLD_S1), B1/B2/B4 (moss off) and B5-B8 (moss on) + the CMT06 parameters.
Realised litterfall C = sum_parts NPP - dVEGC/dt ; litterfall N = sum_parts NUPTAKEST + NUPTAKELAB - dVEGNSTR/dt (VEGNLAB is not per PFT; labile pool change neglected);
resorbed N = sum_parts NRESORB ; tissue C:N = VEGC/VEGNSTR. Parameter-implied: litter N = strn*min(nfall,cfall), litter C = cfall*C  (Vegetation_Bgc.cpp 656, 747, 763-769) -> litter C:N = tissueC:N * max(1,cfall/nfall), resorbed fraction = max(0,1-nfall/cfall)."""
import json, os, numpy as np
from netCDF4 import Dataset
T = os.path.expanduser("~/tem-dev/hg_t2/"); PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]
ARMS = {"F1": "N2_T_RBLD_S1", "B1": "N2_T_GRID_B1S", "B2": "N2_T_GRID_B2S", "B4": "N2_T_GRID_B4S", "B5": "N2_T_GRID_B5S", "B6": "N2_T_GRID_B6S", "B7": "N2_T_GRID_B7S", "B8": "N2_T_GRID_B8S"}
def rd(site, v):
    d = Dataset(T + f"sites2/{site}/output/{v}_yearly_sp.nc"); x = np.array(d.variables[v][:], dtype=float); return np.squeeze(x[(slice(None),) + (slice(None),) * (x.ndim - 3) + (0, 0)] if False else x)
def sq(a):  # drop y,x
    return a[..., 0, 0]
def get(site, v):
    d = Dataset(T + f"sites2/{site}/output/{v}_yearly_sp.nc"); a = np.array(d.variables[v][:], dtype=float); a[a < -1e30] = np.nan; return sq(a)
# parameters CMT06 (B6 copy): cfall/nfall rows by part, cnevenbl etc
P = T + "sites2/N2_T_GRID_B6/params/"
def row(f, lab, a, b):
    L = open(P + f).read().splitlines()[a - 1:b]
    for l in L:
        if l.split("//")[-1].startswith(lab): return [float(x) for x in l.split("//")[0].split()[:7]]
cf = {p: row("cmt_calparbgc.txt", f"cfall({p})", 133, 153) for p in (0, 1, 2)}; nf = {p: row("cmt_calparbgc.txt", f"nfall({p})", 133, 153) for p in (0, 1, 2)}
cnl = row("cmt_bgcvegetation.txt", "cnevenbl", 222, 257); cnw = row("cmt_bgcvegetation.txt", "cnevenbw", 222, 257); cnr = row("cmt_bgcvegetation.txt", "cnevenbr", 222, 257)
par = {}
for i, n in enumerate(PFT):
    d = {}
    for p, pn, cn in ((0, "leaf", cnl), (1, "stem", cnw), (2, "root", cnr)):
        c, nn = cf[p][i], nf[p][i]
        d[pn] = dict(cfall=c, nfall=nn, c2neven=cn[i], litterCN_param=(cn[i] * max(1.0, c / nn) if (nn > 0 and cn[i] > 0 and c > 0) else None), resorb_param=(max(0.0, 1 - nn / c) if c > 0 else None))
    par[n] = d
out = {"param": par, "lcclnc": 41.3, "realised": {}}
W = slice(150, 200)
for k, site in ARMS.items():
    NPP = get(site, "NPP"); VC = get(site, "VEGC"); VN = get(site, "VEGNSTR"); UST = get(site, "NUPTAKEST"); ULAB = get(site, "NUPTAKELAB"); RES = get(site, "NRESORB")
    r = {}
    for i, n in enumerate(PFT):
        npp = NPP[W, :, i].sum(1).mean(); dvc = (VC[199, :, i].sum() - VC[150, :, i].sum()) / 49.0
        up = UST[W, :, i].sum(1).mean() + ULAB[W, i].mean(); dvn = (VN[199, :, i].sum() - VN[150, :, i].sum()) / 49.0
        res = RES[W, :, i].sum(1).mean(); litc = npp - dvc; litn = up - dvn
        parts = {}
        for j, pn in enumerate(("leaf", "stem", "root")):
            c = VC[W, j, i].mean(); s = VN[W, j, i].mean(); parts[pn] = dict(C=c, strn=s, tissueCN=(c / s if s > 0 else None), NPP=NPP[W, j, i].mean(), NUPST=UST[W, j, i].mean(), NRESORB=RES[W, j, i].mean())
        r[n] = dict(NPP=npp, dVEGC=dvc, litC=litc, UPTAKE=up, dVEGN=dvn, litN=litn, litCN=(litc / litn if litn > 1e-6 else None), NRESORB=res, resorb_frac=(res / (res + litn) if (res + litn) > 1e-9 else None), tissueCN=(VC[W, :, i].sum(1).mean() / VN[W, :, i].sum(1).mean() if VN[W, :, i].sum(1).mean() > 0 else None), VEGC=VC[W, :, i].sum(1).mean(), parts=parts)
    out["realised"][k] = r
json.dump(out, open(T + "dataN2/an67a.json", "w"), indent=1, default=float)
f = lambda x, n=1: "-" if x is None else f"{x:.{n}f}"
print("PARAMETERS (CMT06): cfall/nfall/cnevenb by part; param litter C:N = tissue C:N x max(1,cfall/nfall); resorbed frac = max(0, 1-nfall/cfall)")
for n in PFT:
    print(n, {pn: (f(v["cfall"], 3), f(v["nfall"], 3), f(v["c2neven"], 1), f(v["litterCN_param"], 1), f(v["resorb_param"], 3)) for pn, v in par[n].items()})
for k in ARMS:
    print("\n==", k, "(sp150-199)  PFT: NPP litC dVEGC | uptake litN dVEGN | litter C:N | tissue C:N | NRESORB resorb frac")
    for n in PFT:
        v = out["realised"][k][n]; print(f"{n:8s} NPP {f(v['NPP'],2):>7s} litC {f(v['litC'],2):>7s} dVC {f(v['dVEGC'],3):>7s} | up {f(v['UPTAKE'],3):>6s} litN {f(v['litN'],3):>6s} dVN {f(v['dVEGN'],4):>7s} | litCN {f(v['litCN']):>6s} tissCN {f(v['tissueCN']):>6s} | NRESORB {f(v['NRESORB'],3):>6s} frac {f(v['resorb_frac'],3):>6s}")
