# §128b: first-three-mineral N history (yearly eq output) and config switches for every existing build that starts fresh from the uniform 84.2 state (N3 at eq y1 ~ 236 g in CK geometry). Read-only.
import json, sys, os, numpy as np, netCDF4 as nc
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
def g(p, v):
    d = nc.Dataset(p); a = d[v][:]; return np.array(np.ma.filled(a.astype(float), np.nan), float)
def cfg(d):
    m = json.load(open(d / "config.js"))["model_settings"]; return m
out = []
for d in sorted(S.iterdir()):
    o = d / "output"
    if not all((o / f).exists() for f in ("ORGN_yearly_eq.nc", "LAYERTYPE_yearly_eq.nc", "LAYERDZ_yearly_eq.nc")): continue
    try:
        N = g(o / "ORGN_yearly_eq.nc", "ORGN"); T = g(o / "LAYERTYPE_yearly_eq.nc", "LAYERTYPE"); Z = g(o / "LAYERDZ_yearly_eq.nc", "LAYERDZ")
        N = N[:, :, 0, 0]; T = T[:, :, 0, 0]; Z = Z[:, :, 0, 0]
        T = np.nan_to_num(T, nan=-1); N = np.where((N < -9000), np.nan, N)
        ny = N.shape[0]; n3 = np.zeros(ny); n3a = np.zeros(ny); nb = np.zeros(ny); no = np.zeros(ny); top = np.zeros(ny)
        for t in range(ny):
            mi = [i for i in range(N.shape[1]) if T[t, i] == 3]; og = [i for i in range(N.shape[1]) if 0 < T[t, i] <= 2]
            n3[t] = np.nansum(N[t, mi[:3]]); nb[t] = np.nansum(N[t, mi[3:]]); no[t] = np.nansum(N[t, og]); top[t] = np.nansum(Z[t, :mi[0]])
        dl = None
        if (o / "DONLOST_yearly_eq.nc").exists():
            dd = g(o / "DONLOST_yearly_eq.nc", "DONLOST").reshape(ny, -1)[:, 0]; dd = np.where(dd < -9000, np.nan, dd); dl = float(np.nansum(dd))
        m = cfg(d); yrs = [y for y in (1, 50, 100, 250, 500, 600, 700, 1000, 1500, 2000) if y <= ny]
        out.append(dict(site=d.name, ny=ny, mode=m.get("n_rescale_mode", 0), don=m.get("n_don_leach", 0), sol=m.get("n_don_sol"), bnf=m.get("bnf_asym"), norg_up=m.get("n_org_uptake", 0), sh=m.get("n_uptake_shared_cap", 0),
                        thaw=m.get("thawfrac_decomp", 0), N3={y: round(float(n3[y - 1]), 1) for y in yrs}, Nb={y: round(float(nb[y - 1]), 0) for y in yrs}, Norg={y: round(float(no[y - 1]), 1) for y in yrs}, top0=round(float(top[0]), 3), topE=round(float(top[-1]), 3), cumDON=dl))
    except Exception as e:
        out.append(dict(site=d.name, err=str(e)[:80]))
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
fresh = [r for r in out if "N3" in r and 225 <= r["N3"][1] <= 245]
print(len(out), "with yearly layer output;", len(fresh), "fresh (N3 y1 225-245)")
for r in fresh:
    print("%-22s m%s d%s sol%s bnf%s up%s sh%s th%s ny%d | N3 %s | Nb %s | Norg(end) %s DON %s" % (r["site"], r["mode"], r["don"], r["sol"], r["bnf"], r["norg_up"], r["sh"], r["thaw"], r["ny"], r["N3"], list(r["Nb"].values())[::3], list(r["Norg"].values())[-1], None if r["cumDON"] is None else round(r["cumDON"], 1)))
