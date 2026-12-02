#!/usr/bin/env python3
"""§96 item 1 (read-only): gate-on controls G1 (d2m_transfer_gate 1) and G1R (+ rh_frozen_mode 1) vs P0 (same start, same years, gate 0), 300 yr from the CK restart.
Per-layer ORGN change (yearly ORGN), per-layer C change (start = CK restart, end = run restart), C:N profiles, humic (type 2) and organic C/N, column N budget (gate85),
NPP / soil C / MINEC / ALD, first energy_daily / water_daily difference vs P0. usage: g96.py OUT.json"""
import sys, json, numpy as np, netCDF4 as nc
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import gate85 as g, an78b as m
S = Path.home() / "tem-dev/hg_t2/sites2"; CK = S / "N2_T_R89_C_K/output/restart-eq.nc"
def rs(p): r = nc.Dataset(p); return sum(np.asarray(r[v][0, 0, :], float) for v in ("rawc", "soma", "sompr", "somcr")), np.asarray(r["orgn"][0, 0, :], float)
C0, N0 = rs(CK)
def ncv(s, v): a = nc.Dataset(S / s / f"output/{v}_yearly_eq.nc")[v][:]; return np.ma.filled(a.astype(float), np.nan)
def firstdiff(a, b):
    with open(a) as fa, open(b) as fb:
        for i, (x, y) in enumerate(zip(fa, fb)):
            if x != y: return i - 1
    return None
R = {}
for lab, s in (("P0", "N2_T_R91_P_P0"), ("G1", "N2_T_R96_G_G1"), ("G1R", "N2_T_R96_G_G1R")):
    C1, N1 = rs(S / s / "output/restart-eq.nc"); OR = ncv(s, "ORGN")[:, :, 0, 0]; DZ = ncv(s, "LAYERDZ")[-1, :, 0, 0]; TY = ncv(s, "LAYERTYPE")[-1, :, 0, 0]
    nl = int(np.sum(np.isfinite(DZ) & (DZ > 0) & (DZ < 1e30))); z = np.cumsum(DZ[:nl]) - DZ[:nl]; ny = OR.shape[0]
    lay = [dict(il=i, type=int(TY[i]), z=float(z[i]), dz=float(DZ[i]), C0=float(C0[i]), C1=float(C1[i]), N0=float(N0[i]), N1=float(N1[i]),
                dN_per_m_kyr=float((N1[i] - N0[i]) / DZ[i] / ny * 1000), dC_per_m_yr=float((C1[i] - C0[i]) / DZ[i] / ny),
                CN0=float(C0[i] / N0[i]) if N0[i] > 0 else None, CN1=float(C1[i] / N1[i]) if N1[i] > 0 else None,
                dN_first100_last100=float(OR[-1, i] - OR[ny - 100, i] - (OR[99, i] - OR[0, i])) if ny >= 200 else None) for i in range(nl)]
    V = g.load([s]); G = g.gate(V, 201, 300); Gall = g.gate(V, 1, 300)
    npp = np.nan_to_num(np.asarray(m.ysum(s, "NPP", "eq"), float)); ald = ncv(s, "ALD")[:, 0, 0]
    sh, dp, mi = (ncv(s, v)[:, 0, 0] for v in ("SHLWC", "DEEPC", "MINEC"))
    orgN = lambda N: float(sum(N[l["il"]] for l in lay if l["type"] in (0, 1, 2))); humN = lambda N: float(sum(N[l["il"]] for l in lay if l["type"] == 2)); humC = lambda C: float(sum(C[l["il"]] for l in lay if l["type"] == 2))
    fro = [l for l in lay if l["z"] >= 0.85]
    r = dict(site=s, layers=lay, gate201_300=G, gate1_300=Gall, NPP_201_300=float(npp[200:300].mean()), ALD_201_300=float(np.nanmean(ald[200:300])),
             soilC_201_300=float((sh + dp + mi)[200:300].mean()), MINEC_drift=g.drift(mi[200:300]), MINEC_end=float(mi[-1]), SHLWC_end=float(sh[-1]), DEEPC_end=float(dp[-1]),
             organic_N_start=orgN(N0), organic_N_end=orgN(N1), humic_N_start=humN(N0), humic_N_end=humN(N1), humic_C_start=humC(C0), humic_C_end=humC(C1),
             frozen_dN_per_m_kyr_mean=float(np.mean([l["dN_per_m_kyr"] for l in fro])), frozen_dN_total=float(sum(l["N1"] - l["N0"] for l in fro)),
             frozen_dC_per_m_yr_mean=float(np.mean([l["dC_per_m_yr"] for l in fro])), column_N_start=float(N0[:nl].sum()), column_N_end=float(N1[:nl].sum()),
             CN_org_201_300=float(np.mean(((sh + dp) / np.nansum(np.where(np.isin(ncv(s, "LAYERTYPE")[:, :, 0, 0], [0, 1, 2]) & (ncv(s, "LAYERDZ")[:, :, 0, 0] > 0) & (ncv(s, "LAYERDZ")[:, :, 0, 0] < 1e30), OR, 0.0), axis=1))[200:300])))
    if lab != "P0":
        r["energy_first_diff_day"] = firstdiff(S / s / "output/energy_daily.csv", S / "N2_T_R91_P_P0/output/energy_daily.csv")
        r["water_first_diff_day"] = firstdiff(S / s / "output/water_daily.csv", S / "N2_T_R91_P_P0/output/water_daily.csv")
        a0 = ncv("N2_T_R91_P_P0", "ALD")[:300, 0, 0]; dd = np.where(ald[:300] != a0)[0]; r["ALD_first_diff_year"] = int(dd[0]) if len(dd) else None
        n0 = np.nan_to_num(np.asarray(m.ysum("N2_T_R91_P_P0", "NPP", "eq"), float)); dn = np.where(npp[:300] != n0[:300])[0]; r["NPP_first_diff_year"] = int(dn[0]) if len(dn) else None
    R[lab] = r
    print(lab, "frozen dN %.2f g/m/kyr total %.3f | frozen dC %.3f g/m/yr | org N %.1f->%.1f hum N %.1f->%.1f hum C %.0f->%.0f | col N %.1f->%.1f | gain %.4f res %.1e/%.1e %s | NPP %.2f ALD %.3f soilC %.0f MINEC drift %.3f CNorg %.1f | E %s W %s ALD1 %s NPP1 %s" % (
        lab, r["frozen_dN_per_m_kyr_mean"], r["frozen_dN_total"], r["frozen_dC_per_m_yr_mean"], r["organic_N_start"], r["organic_N_end"], r["humic_N_start"], r["humic_N_end"], r["humic_C_start"], r["humic_C_end"],
        r["column_N_start"], r["column_N_end"], G["gain"], G["residual_mean"], G["residual_max_abs"], G["closure"], r["NPP_201_300"], r["ALD_201_300"], r["soilC_201_300"], r["MINEC_drift"], r["CN_org_201_300"],
        r.get("energy_first_diff_day"), r.get("water_first_diff_day"), r.get("ALD_first_diff_year"), r.get("NPP_first_diff_year")))
for lab in R:
    print(lab, " ".join("L%d:%.1f/%s" % (l["il"], l["dN_per_m_kyr"], "%.0f" % l["CN1"] if l["CN1"] else "-") for l in R[lab]["layers"]))
    print(lab, "dC/m/yr", " ".join("L%d:%.2f" % (l["il"], l["dC_per_m_yr"]) for l in R[lab]["layers"]))
json.dump(R, open(sys.argv[1], "w"), indent=1, default=float)
