#!/usr/bin/env python3
"""§100 item 1 (lean, read-only): gate 3 + rh_deep_frozen_mode 1 vs the gate-3 CK (N2_T_R98_G_G3T), yrs 201-300: never-thawed mineral layers dC/dN
(top >= max ALD of the run; matched to the CK start by mineral order), N closure (gate85), ALD, NPP, T5 (gate-3 CK values from §99 dataN99_t5.json).
Bands §79: T5 pass <= 0.1 K, REVIEW 0.1-0.5; ALD pass <= 2 cm, REVIEW 2-5. usage: a100i.py OUT.json SITE"""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
H = Path.home() / "tem-dev"; S = H / "hg_t2/sites2"; s = sys.argv[2]; REF = "N2_T_R98_G_G3T"
T5r = json.load(open(H / "nextract/wt/docs_src/nextract/regs99/data/dataN99_t5.json"))
def rs(p): r = nc.Dataset(p); return sum(np.asarray(r[v][0, 0, :], float) for v in ("rawc", "soma", "sompr", "somcr")), np.asarray(r["orgn"][0, 0, :], float)
def prof(site):
    DZ = np.ma.filled(nc.Dataset(S / site / "output/LAYERDZ_yearly_eq.nc")["LAYERDZ"][-1, :, 0, 0].astype(float), np.nan); TY = np.ma.filled(nc.Dataset(S / site / "output/LAYERTYPE_yearly_eq.nc")["LAYERTYPE"][-1, :, 0, 0].astype(float), np.nan)
    n = int(np.sum(np.isfinite(DZ) & (DZ > 0) & (DZ < 1e30))); return DZ[:n], TY[:n].astype(int), np.cumsum(DZ[:n]) - DZ[:n]
def band(x, p, r): x = abs(x); return "pass" if x <= p else ("REVIEW" if x <= r else "FAIL")
C0, N0 = rs(S / "N2_T_R89_C_K/output/restart-eq.nc"); dz0, ty0, z0 = prof("N2_T_R89_C_K"); m0 = [i for i in range(len(dz0)) if ty0[i] == 3]
C1, N1 = rs(S / s / "output/restart-eq.nc"); dz, ty, z = prof(s); m1 = [i for i in range(len(dz)) if ty[i] == 3]
ald = np.asarray(m.rd(s, "ALD", "yearly", "eq"), float).reshape(-1); amax = float(np.nanmax(ald)); ny = len(ald)
fro = [dict(il=i, z=float(z[i]), dC_g_per_m_yr=float((C1[i] - C0[j]) / dz[i] / ny), dN_g_per_m_yr=float((N1[i] - N0[j]) / dz[i] / ny)) for i, j in zip(m1, m0) if z[i] >= amax and z0[j] >= amax]
G = g.gate(g.load([s]), 201, 300); npp = np.nan_to_num(np.asarray(m.ysum(s, "NPP", "eq"), float)); nref = np.nan_to_num(np.asarray(m.ysum(REF, "NPP", "eq"), float))
t = m.thermal(s, "eq", 200, 300)
R = dict(site=s, ref=REF, never_thawed=fro, nt_max_abs_dC=max(abs(f["dC_g_per_m_yr"]) for f in fro), nt_max_abs_dN=max(abs(f["dN_g_per_m_yr"]) for f in fro),
         Nclosure=dict((k, G[k]) for k in ("gain", "residual_mean", "residual_max_abs", "closure")), NPP=float(npp[200:300].mean()), NPP_ref=float(nref[200:300].mean()),
         ALD=float(np.nanmean(ald[200:300])), ALD_ref=T5r["ALD"]["gate3"])
R["dNPP_pct"] = 100 * (R["NPP"] / R["NPP_ref"] - 1); R["dALD_cm"] = 100 * (R["ALD"] - R["ALD_ref"]); R["ALD_band"] = band(R["dALD_cm"], 2, 5)
for k in ("T005_JJA", "T005_DJF", "T005_ann"): d = t[k] - T5r[k]["gate3"]; R[k] = dict(v=t[k], ref=T5r[k]["gate3"], d=d, band=band(d, 0.1, 0.5))
act = [(i, float(z[i]), float(C1[i] / N1[i])) for i in m1 if z[i] < R["ALD"] and N1[i] > 0]; R["active_mineral_CN"] = act
print(json.dumps({k: v for k, v in R.items() if k != "never_thawed"})); print("never-thawed", " ".join("L%d:%.4f/%.6f" % (f["il"], f["dC_g_per_m_yr"], f["dN_g_per_m_yr"]) for f in fro))
json.dump(R, open(sys.argv[1], "w"), indent=1)
