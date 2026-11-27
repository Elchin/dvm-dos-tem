#!/usr/bin/env python3
"""Section 50 analysis (read-only on outputs): K3P2 pair on the cnevena-0 parameter copy, A veg_rm_n_release 0 vs B 1
(binP29VRN). Both runs stopped at the per-run time limit (EXIT 124) after 128 complete sp years (of 200): all numbers
use years 78-127 (last 50 complete) unless noted. With y and m both set dvmdostem wrote only the monthly files for
VEGC/VEGNSTR/NPP/NRESORB/VEGNLAB: yearly per-part states = December value, fluxes = 12-month sums. Demand C:N:
with cnevena 0 c2neven = max(cnevenb, cnevenmin) x (1 + dc2n CO2) does not depend on the vegetation state or the
switch, so it is taken from the section 48 CNV_B restart (same parameters, same CO2; the killed runs' restart-sp.nc
is not used). Give-ups: NSB monthly lines (field 3 = bitmask of PFTs whose vegetation integration gave up that
month; field 4 = soil safety net), the end-of-run summaries are missing. N closure: yearly d(VEGNTOT+ORGN+AVLN+DEADN
+DWDN) - (NINPUT - NLOST) - d(debt). Identity: A vs section 48 CNV_B (old binary) over the 128 common years.
-> dataN2/an50.json + printed tables."""
import json
from pathlib import Path
import numpy as np, netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
src = (T / "src/norg/an_ng.py").read_text(); exec(src[:src.index("\nR = {")])
TG = json.load(open(T / "dataN2/an46.json"))["targets"]; P7 = slice(0, 7)
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]
def raw(d, v, res="yearly"):
    with nc.Dataset(d / f"output/{v}_{res}_sp.nc") as f:
        x = f.variables[v]; x.set_auto_mask(False); a = np.array(x[:], float)[..., 0, 0]; a = np.where((np.abs(a) > 1e20) | (a <= -9990.0), np.nan, a); return a, x.dimensions
def nyears(d): a, _ = raw(d, "ORGN"); return int(np.isfinite(a).sum())
NY = min(nyears(S2 / "N2_T_VRN_A"), nyears(S2 / "N2_T_VRN_B")); Y0, Y1 = NY - 50, NY
with nc.Dataset(S2 / "N2_T_CNV_B/output/restart-sp.nc") as f: C2N = np.array(f.variables["vegC2N"][0, 0, :, :7], float)
def mpart(d, v, kind):
    a, dm = raw(d, v, "monthly"); assert dm[1:3] == ("pftpart", "pft"), dm; a = a[:NY * 12, :, P7].reshape(NY, 12, 3, 7)
    return (a[:, 11] if kind == "state" else a.sum(1)), a
def gu(d, nyr):
    G = np.zeros(10, int); soil = 0; months = 0
    for l in (d / "run.log").read_text(errors="ignore").splitlines():
        if l.startswith("NSB "):
            f = l.split(); y, g, s = int(f[1]), int(f[3]), int(f[4])
            if y < nyr:
                months += 1; soil += s
                for ip in range(10): G[ip] += (g >> ip) & 1
    return G[:7].tolist(), soil, months
def closure(d):
    g = lambda v: raw(d, v)[0][:NY]
    st = g("VEGNTOT") + g("ORGN") + g("AVLN") + g("DEADN") + g("DWDN"); res = np.diff(st) - (g("NINPUT") - g("NLOST"))[1:]
    D = debt(d / "run.log")
    if D:
        n = min(len(v) for v in D.values()); tot = np.array([sum(D[ip][k] for ip in D) for k in range(min(n, NY))]); m = min(len(res), len(tot) - 1)
        res = res[-m:] - np.diff(tot)[-m:] if m > 0 else res
    return res, D
def run(name):
    d = S2 / name; m = lambda a: np.nanmean(a[Y0:Y1], 0)
    C, Cmo = mpart(d, "VEGC", "state"); N, Nmo = mpart(d, "VEGNSTR", "state"); NPP, NPPmo = mpart(d, "NPP", "flux"); NRS, NRmo = mpart(d, "NRESORB", "flux")
    UST = raw(d, "NUPTAKEST")[0][:NY, :, P7]; ULAB = raw(d, "NUPTAKELAB")[0][:NY, P7]; UORG = raw(d, "NUPTAKEORG")[0][:NY, P7]
    GPP = raw(d, "GPP")[0][:NY, P7]; INNPP = raw(d, "INNPP")[0][:NY, P7]; LAB = raw(d, "VEGNLAB", "monthly")[0][:NY * 12].reshape(NY, 12)
    Cm, Nm, NPPm = m(C), m(N), m(NPP); npt = NPPm.sum(0); CN = np.where(Nm > 0, Cm / np.where(Nm > 0, Nm, 1), np.nan)
    rat = np.where((C2N > 0) & np.isfinite(CN), CN / np.where(C2N > 0, C2N, 1), np.nan)
    cyc = lambda a: np.nanmean(a[NY - 10:NY], 0)   # last 10 complete years, monthly cycle
    mon = {PFT[ip]: {part: {"C": cyc(Cmo)[:, j, ip].tolist(), "N": cyc(Nmo)[:, j, ip].tolist(), "NPP": cyc(NPPmo)[:, j, ip].tolist(), "NRESORB": cyc(NRmo)[:, j, ip].tolist()}
                     for part, j in (("leaf", 0), ("root", 2))} for ip in range(7)}
    # release estimate: months with npp<0, -npp x N/C of the previous month-end state
    cm = Cmo.reshape(NY * 12, 3, 7); nm_ = Nmo.reshape(NY * 12, 3, 7); pm = NPPmo.reshape(NY * 12, 3, 7)
    pc = np.concatenate([cm[:1], cm[:-1]]); pn = np.concatenate([nm_[:1], nm_[:-1]])
    rel = np.where((pm < 0) & (pc > 0), -pm * pn / np.where(pc > 0, pc, 1), 0.0).reshape(NY, 12, 3, 7).sum(1)
    res, D = closure(d); G, soil, months = gu(d, NY); Gl, soill, _ = gu(d, Y0)
    NO = norgl(d / "run.log"); num = den = 0.0
    for ip in (1, 2):
        if ip in NO: v = NO[ip][Y0:Y1]; num += (v[:, 0] - v[:, 2]).sum(); den += v[:, 3].sum()
    up = m(UST).sum(0) + m(ULAB)
    r = dict(run=name, years=[Y0, Y1 - 1], C=Cm.tolist(), N=Nm.tolist(), CN=CN.tolist(), c2neven=C2N.tolist(), ratio=rat.tolist(),
             NPP_part=NPPm.tolist(), NPP_pft=npt.tolist(), alloc=(NPPm / np.where(npt > 0, npt, 1)).tolist(), GPP_pft=m(GPP).tolist(), INNPP_pft=m(INNPP).tolist(),
             CUE_pft=(npt / np.where(m(GPP) > 0, m(GPP), 1)).tolist(), uptake_pft=up.tolist(), uptake_org_pft=m(UORG).tolist(), uptake_over_NPP_pft=(up / np.where(npt > 0, npt, 1)).tolist(),
             nresorb_part=m(NRS).tolist(), release_est_part=m(rel).tolist(), labn_cycle=cyc(LAB).tolist(), monthly=mon,
             NPP_tot=float(npt.sum()), GPP_tot=float(m(GPP).sum()), VEGC_tot=float(Cm.sum()), VEGNSTR_tot=float(Nm.sum()),
             NETNMIN=float(m(raw(d, "NETNMIN")[0][:NY])), uptake=float(up.sum()), NUPTAKEORG=float(m(UORG).sum()), org_share_gram=num / den if den > 0 else None,
             VEGNTOT=float(m(raw(d, "VEGNTOT")[0][:NY])), AVLN_end=float(raw(d, "AVLN")[0][NY - 1]), ORGN_end=float(raw(d, "ORGN")[0][NY - 1]),
             NLOST=float(m(raw(d, "NLOST")[0][:NY])), Nres_series=res.tolist(), Nres_mean=float(res.mean()), Nres_max=float(np.abs(res).max()),
             Nres_last50_absmax=float(np.abs(res[-50:]).max()), giveup_months_pft=G, soil_safetynet_months=soil, nsb_months=months,
             giveup_months_pft_to_Y0=Gl, debt_end_pft={ip: float(v[min(NY, len(v)) - 1]) for ip, v in D.items()}, debt_max={ip: float(max(v[:NY])) for ip, v in D.items()})
    return r
A = run("N2_T_VRN_A"); B = run("N2_T_VRN_B")
GC, soilC, monC = gu(S2 / "N2_T_CNV_B", NY); GCall, soilCall, _ = gu(S2 / "N2_T_CNV_B", 200)
# identity A vs section 48 CNV_B: every variable of the common yearly files over the 128 common years; per-part
# yearly CNV_B VEGC/VEGNSTR vs A December monthly, NPP/NRESORB vs A 12-month sums
idn = {"files": [], "vars": 0, "differing": [], "years": NY}; da, db = S2 / "N2_T_VRN_A/output", S2 / "N2_T_CNV_B/output"
for f in sorted(set(p.name for p in da.glob("*_yearly_sp.nc")) & set(p.name for p in db.glob("*_yearly_sp.nc"))):
    with nc.Dataset(da / f) as x, nc.Dataset(db / f) as y:
        idn["files"].append(f)
        for v in sorted(set(x.variables) & set(y.variables)):
            a = x.variables[v]; b = y.variables[v]; a.set_auto_mask(False); b.set_auto_mask(False); aa = np.asarray(a[:]); bb = np.asarray(b[:]); idn["vars"] += 1
            if "time" in a.dimensions and a.dimensions[0] == "time": aa, bb = aa[:NY], bb[:NY]
            if not (aa.shape == bb.shape and aa.dtype == bb.dtype and aa.tobytes() == bb.tobytes()): idn["differing"].append(f"{f}:{v}")
part = {}
for v, kind in (("VEGC", "state"), ("VEGNSTR", "state"), ("NPP", "flux"), ("NRESORB", "flux")):
    yA = mpart(S2 / "N2_T_VRN_A", v, kind)[0]; yB = raw(S2 / "N2_T_CNV_B", v)[0][:NY, :, P7]
    part[v] = dict(max_abs=float(np.nanmax(np.abs(yA - yB))), bitwise=bool(np.array_equal(yA, yB)), max_rel=float(np.nanmax(np.abs(yA - yB) / np.maximum(np.abs(yB), 1e-12))))
idn["per_part_from_monthly"] = part
gate = dict(sedge_leaf_CN_over_demand_A=A["ratio"][0][1], sedge_leaf_CN_over_demand_B=B["ratio"][0][1], sedge_leaf_within_20pct=bool(abs(B["ratio"][0][1] - 1) <= 0.2),
            sedge_root_CN_change=B["CN"][2][1] / A["CN"][2][1] - 1, root_change_lt_5pct=bool(abs(B["CN"][2][1] / A["CN"][2][1] - 1) < 0.05),
            Nres_max_A=A["Nres_max"], Nres_max_B=B["Nres_max"], Nres_ok=bool(B["Nres_max"] <= 1e-4),
            giveup_months_A=A["giveup_months_pft"], giveup_months_B=B["giveup_months_pft"], soil_A=A["soil_safetynet_months"], soil_B=B["soil_safetynet_months"],
            no_new_giveups=bool(sum(B["giveup_months_pft"]) <= sum(A["giveup_months_pft"]) and B["soil_safetynet_months"] <= A["soil_safetynet_months"]))
gate["PASS"] = bool(gate["sedge_leaf_within_20pct"] and gate["root_change_lt_5pct"] and gate["Nres_ok"] and gate["no_new_giveups"])
O = dict(A=A, B=B, gate=gate, ident_A_vs_s48_CNV_B=idn, CNV_B_giveup_months_first128=GC, CNV_B_giveup_months_all200=GCall, CNV_B_soil_first128=soilC,
         n_years=NY, last50=[Y0, Y1 - 1], targets=TG)
(T / "dataN2/an50.json").write_text(json.dumps(O) + "\n")
fm = lambda x: "  ".join(f"{v:8.3f}" if v is not None and np.isfinite(v) else "     nan" for v in x)
print("complete years", NY, "| last 50:", Y0, "-", Y1 - 1)
print("identity A vs s48 CNV_B (years 0-%d):" % (NY - 1), len(idn["files"]), "yearly files,", idn["vars"], "vars, differing:", idn["differing"])
print("  per-part (A monthly Dec/sum vs CNV_B yearly):", json.dumps(part))
print("  CNV_B give-up months first 128 yrs", GC, "all 200", GCall, "soil", soilC)
print("GATE", json.dumps(gate))
for R in (A, B):
    print(f"\n===== {R['run']}"); print("PFT            ", "  ".join(f"{p:>8s}" for p in PFT))
    for j, pn in ((0, "leaf"), (2, "root")):
        for key in ("C", "N", "CN", "c2neven", "ratio", "alloc", "nresorb_part", "release_est_part"): print(f"{key[:10]:10s} {pn:4s}", fm(R[key][j]))
    for key in ("NPP_pft", "GPP_pft", "CUE_pft", "uptake_pft", "uptake_org_pft", "uptake_over_NPP_pft"): print(f"{key[:15]:15s}", fm(R[key]))
    for k in ("NPP_tot", "GPP_tot", "VEGC_tot", "VEGNSTR_tot", "NETNMIN", "uptake", "NUPTAKEORG", "org_share_gram", "Nres_mean", "Nres_max", "Nres_last50_absmax",
              "giveup_months_pft", "giveup_months_pft_to_Y0", "soil_safetynet_months", "debt_end_pft", "debt_max", "AVLN_end", "ORGN_end", "NLOST", "VEGNTOT"):
        print(f"  {k}: {R.get(k)}")
s = B["monthly"]["Sedge"]; a_ = A["monthly"]["Sedge"]
print("\nsedge monthly (last-10-yr cycle): A leaf C N CN | B leaf C N CN | B leaf NPP NRESORB | A root CN | B root CN")
for i in range(12):
    print(f"{i+1:2d} A {a_['leaf']['C'][i]:7.2f} {a_['leaf']['N'][i]:6.3f} {a_['leaf']['C'][i]/a_['leaf']['N'][i]:6.1f} | B {s['leaf']['C'][i]:7.2f} {s['leaf']['N'][i]:6.3f} {s['leaf']['C'][i]/s['leaf']['N'][i]:6.1f} | {s['leaf']['NPP'][i]:7.3f} {s['leaf']['NRESORB'][i]:7.4f} | {a_['root']['C'][i]/a_['root']['N'][i]:6.1f} | {s['root']['C'][i]/s['root']['N'][i]:6.1f}")
