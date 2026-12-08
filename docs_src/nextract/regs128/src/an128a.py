# §128a: scan existing site dirs: config switches (n_rescale_mode, n_don_leach, n_don_sol, bnf, ...), eq length, first mineral layer from restart-pr / restart-eq. Read-only.
import json, sys, numpy as np, netCDF4 as nc, glob, os
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"
def rs(p):
    d = nc.Dataset(p); g = lambda v: np.array(np.ma.filled(d[v][:].astype(float), np.nan), float)[0, 0]
    C = g("rawc") + g("soma") + g("sompr") + g("somcr"); N = g("orgn"); T = np.nan_to_num(g("TYPEsoil"), nan=-1); Z = g("DZsoil")
    for a in (C, N, Z): a[(a < -9000) | (np.abs(a) > 1e20)] = np.nan
    top = np.concatenate([[0], np.nancumsum(np.nan_to_num(Z))[:-1]]); n = int(np.sum(T >= 0)); mi = [i for i in range(n) if T[i] == 3]
    og = [i for i in range(n) if 0 < T[i] <= 2]
    return dict(n=n, mi=mi, C=C, N=N, top=top, Z=Z, T=T, og=og)
rows = []
for d in sorted(S.iterdir()):
    pr, eq, cf = d / "output/restart-pr.nc", d / "output/restart-eq.nc", d / "config.js"
    if not (pr.exists() and eq.exists() and cf.exists()): continue
    try:
        c = json.load(open(cf)); m = c["model_settings"]
    except Exception as e: continue
    ey = None
    for f in ("ORGN_yearly_eq.nc", "ALD_yearly_eq.nc", "NPP_monthly_eq.nc"):
        if (d / "output" / f).exists():
            try:
                dd = nc.Dataset(d / "output" / f); L = dd.dimensions["time"].size; ey = L if "yearly" in f else L // 12; break
            except Exception: pass
    try:
        a, b = rs(pr), rs(eq)
    except Exception as e: continue
    if not a["mi"] or not b["mi"]: continue
    def f(x, k):
        i = x["mi"][0]; return dict(idx=i, top=float(x["top"][i]), C=float(x["C"][i]), N=float(x["N"][i]), CN=float(x["C"][i] / x["N"][i]))
    r = dict(site=d.name, mode=m.get("n_rescale_mode", 0), don=m.get("n_don_leach", 0), sol=m.get("n_don_sol", None), eqyrs=ey,
             bnf=(m.get("bnf_scheme"), m.get("bnf_asym")), norg=m.get("n_org_param_file") is not None and bool(m.get("n_org_uptake")), shared=m.get("n_uptake_shared_cap"),
             tcfix=(m.get("n_leach_fix"), m.get("n_leach_curn_fix"), m.get("thawfrac_decomp"), m.get("n_cut_cn_neutral")),
             nlay_pr=a["n"], nlay_eq=b["n"], pr=f(a, 0), eq=f(b, 0),
             Nmin_pr=float(np.nansum(a["N"][a["mi"]])), Nmin_eq=float(np.nansum(b["N"][b["mi"]])), Cmin_pr=float(np.nansum(a["C"][a["mi"]])),
             Nb_pr=float(np.nansum(a["N"][a["mi"][3:]])), Nb_eq=float(np.nansum(b["N"][b["mi"][3:]])),
             N3_pr=float(np.nansum(a["N"][a["mi"][:3]])), N3_eq=float(np.nansum(b["N"][b["mi"][:3]])), Norg_pr=float(np.nansum(a["N"][a["og"]])), Norg_eq=float(np.nansum(b["N"][b["og"]])),
             CNeq3=[round(float(b["C"][i] / b["N"][i]), 1) for i in b["mi"][:3]])
    rows.append(r)
json.dump(rows, open(sys.argv[1], "w"), indent=1, default=float)
print(len(rows), "sites with pr+eq restarts")
import collections
g = collections.defaultdict(list)
for r in rows: g[(r["mode"], r["don"], r["sol"], r["eqyrs"])].append(r)
for k, v in sorted(g.items(), key=lambda kv: str(kv[0])):
    print(k, len(v), "e.g.", v[0]["site"], "first-mineral CN pr->eq %.1f -> %.1f" % (v[0]["pr"]["CN"], v[0]["eq"]["CN"]))
