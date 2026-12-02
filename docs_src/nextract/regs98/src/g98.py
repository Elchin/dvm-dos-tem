#!/usr/bin/env python3
"""§98 item 1/3 (read-only): gate-3 first check (and FRZRH arms). Per site vs P0 (gate 0, same start and years) over yrs 201-300:
ALD (band §79: pass <= 2 cm, REVIEW 2-5, FAIL > 5), T5 JJA/DJF/ann (only where TLAYER exists; band pass <= 0.1 K, REVIEW 0.1-0.5, FAIL > 0.5), organic
thickness and organic N (no thickening: thickness <= P0 + 0.005 m and organic N <= P0 + 2 %, PROPOSED in PLAN_gate_variant_s97), never-thawed mineral
layers (top >= max ALD over the run; matched to the CK start by mineral order) dC/dN per layer, active mineral C:N, NPP, N closure (gate85) and
C closure (an78c formula, where RHSOM/RHDWD/DEADC/DWDC exist). usage: g98.py OUT.json SITE..."""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; CK = S / "N2_T_R89_C_K"
def rs(p): r = nc.Dataset(p); return sum(np.asarray(r[v][0, 0, :], float) for v in ("rawc", "soma", "sompr", "somcr")), np.asarray(r["orgn"][0, 0, :], float)
def ncv(s, v, f="yearly"): p = S / s / f"output/{v}_{f}_eq.nc"; return np.ma.filled(nc.Dataset(p)[v][:].astype(float), np.nan) if p.exists() else None
def prof(s, yi):
    DZ = ncv(s, "LAYERDZ")[yi, :, 0, 0]; TY = ncv(s, "LAYERTYPE")[yi, :, 0, 0]
    nl = int(np.sum(np.isfinite(DZ) & (DZ > 0) & (DZ < 1e30))); return DZ[:nl], TY[:nl].astype(int), np.cumsum(DZ[:nl]) - DZ[:nl]
C0, N0 = rs(CK / "output/restart-eq.nc"); dz0, ty0, z0 = prof("N2_T_R89_C_K", -1); min0 = [i for i in range(len(dz0)) if ty0[i] == 3]
def band(x, p, r): x = abs(x); return "pass" if x <= p else ("REVIEW" if x <= r else "FAIL")
R = {}
for s in ["N2_T_R91_P_P0"] + sys.argv[2:]:
    C1, N1 = rs(S / s / "output/restart-eq.nc"); dz, ty, z = prof(s, -1); ny = ncv(s, "ORGN").shape[0]
    ald = ncv(s, "ALD")[:, 0, 0]; aldmax = float(np.nanmax(ald))
    org = [i for i in range(len(dz)) if ty[i] in (0, 1, 2)]; mins = [i for i in range(len(dz)) if ty[i] == 3]
    orgthick = []
    DZa, TYa = ncv(s, "LAYERDZ")[:, :, 0, 0], ncv(s, "LAYERTYPE")[:, :, 0, 0]
    for y in range(200, min(300, DZa.shape[0])):
        ok = np.isfinite(DZa[y]) & (DZa[y] > 0) & (DZa[y] < 1e30) & np.isin(TYa[y], [0, 1, 2]); orgthick.append(float(DZa[y][ok].sum()))
    fro = []
    for k, i in enumerate(mins):
        if k >= len(min0): break
        j = min0[k]
        if z[i] >= aldmax and z0[j] >= aldmax:
            fro.append(dict(il=i, il0=j, z=float(z[i]), dz=float(dz[i]), dC_g_per_m_yr=float((C1[i] - C0[j]) / dz[i] / ny), dN_g_per_m_yr=float((N1[i] - N0[j]) / dz[i] / ny),
                            dC_tot=float(C1[i] - C0[j]), dN_tot=float(N1[i] - N0[j])))
    act = [dict(il=i, z=float(z[i]), CN=float(C1[i] / N1[i])) for i in mins if z[i] < float(np.nanmean(ald[200:300])) and N1[i] > 0]
    V = g.load([s]); G = g.gate(V, 201, min(300, ny)); Ga = g.gate(V, 1, ny)
    npp = np.nan_to_num(np.asarray(m.ysum(s, "NPP", "eq"), float))
    r = dict(site=s, years=ny, NPP_201_300=float(npp[200:300].mean()), ALD_201_300=float(np.nanmean(ald[200:300])), ALD_max=aldmax,
             organic_thick_201_300=float(np.mean(orgthick)) if orgthick else None, organic_thick_end=float(sum(dz[i] for i in org)),
             organic_N_end=float(sum(N1[i] for i in org)), organic_C_end=float(sum(C1[i] for i in org)), never_thawed=fro,
             never_thawed_dC_tot=float(sum(f["dC_tot"] for f in fro)), never_thawed_dN_tot=float(sum(f["dN_tot"] for f in fro)),
             never_thawed_max_abs_dC_per_m_yr=float(max([abs(f["dC_g_per_m_yr"]) for f in fro] or [0])), never_thawed_max_abs_dN_per_m_yr=float(max([abs(f["dN_g_per_m_yr"]) for f in fro] or [0])),
             active_mineral_CN=act, Nclosure_201=dict((k, G[k]) for k in ("gain", "residual_mean", "residual_max_abs", "closure")),
             Nclosure_all=dict((k, Ga[k]) for k in ("gain", "residual_mean", "residual_max_abs", "closure")))
    if ncv(s, "RHSOM", "yearly") is not None or ncv(s, "RHSOM", "monthly") is not None:
        try:
            vg = m.rd(s, "VEGC", "monthly", "eq"); vg = np.nansum(vg.reshape(vg.shape[0], -1), axis=1).reshape(-1, 12)[:, 11]
            st = sum(np.asarray(m.ysum(s, v, "eq"), float) for v in ("MINEC", "SHLWC", "DEEPC", "DEADC", "DWDC")) + vg
            fl = np.asarray(m.ysum(s, "NPP", "eq"), float) - np.asarray(m.ysum(s, "RHSOM", "eq"), float) - np.asarray(m.ysum(s, "RHDWD", "eq"), float)
            res = np.diff(st) - fl[1:]; r["Cclosure"] = dict(mean=float(res.mean()), max_abs=float(np.abs(res).max()), max_abs_201_300=float(np.abs(res[199:299]).max()))
        except Exception as e: r["Cclosure"] = "error " + str(e)
    if ncv(s, "TLAYER", "monthly") is not None:
        t = m.thermal(s, "eq", 200, 300); r["T5"] = dict(JJA=t["T005_JJA"], DJF=t["T005_DJF"], ann=t["T005_ann"])
    R[s] = r
P = R["N2_T_R91_P_P0"]
for s, r in R.items():
    if s == P["site"]: continue
    d = 100 * (r["ALD_201_300"] - P["ALD_201_300"])
    r["vsP0"] = dict(dALD_cm=d, ALD_band=band(d, 2, 5), dNPP_pct=100 * (r["NPP_201_300"] / P["NPP_201_300"] - 1),
                     dorg_thick_m=r["organic_thick_201_300"] - P["organic_thick_201_300"], dorg_N_pct=100 * (r["organic_N_end"] / P["organic_N_end"] - 1))
    r["vsP0"]["no_org_thickening"] = bool(r["vsP0"]["dorg_thick_m"] <= 0.005 and r["vsP0"]["dorg_N_pct"] <= 2.0)
for s, r in R.items():
    print(s, json.dumps({k: v for k, v in r.items() if k not in ("never_thawed", "active_mineral_CN")}, default=float))
    print("  never-thawed", " ".join("L%d:%.4f/%.6f" % (f["il"], f["dC_g_per_m_yr"], f["dN_g_per_m_yr"]) for f in r["never_thawed"]))
    print("  active CN", " ".join("L%d(z%.2f):%.0f" % (a["il"], a["z"], a["CN"]) for a in r["active_mineral_CN"]))
json.dump(R, open(sys.argv[1], "w"), indent=1, default=float)
