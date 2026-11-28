#!/usr/bin/env python3
"""Section 54 analysis (read-only on outputs): K3P2 pair on the section 53 B config (cnevena-0 parameter copy, mode 3 +
NORG + conserve 2, veg_rm_n_release 1, n_cut_cn_neutral 1, thawfrac_decomp 1), A rh_frozen_mode 0, B 1 (binP29CNN,
existing option), 200 sp years. Years 150-199. Net N mineralisation, RHSOM and NIMMOB from the MONTHLY column files
(yearly = 12-month sum; winter = Nov-Apr); gross mineralisation estimated as NETNMIN + NIMMOB. Soil C: SHLWC/DEEPC/MINEC and SOMRAWC/SOMA/SOMPR/SOMCR (column), DEADC, DWDC. N closure as sections 50/52;
ecosystem C closure: yearly d(VEGC + DEADC + DWDC + SOMRAWC + SOMA + SOMPR + SOMCR) - (NPP - RHSOM - RHDWD); vegetation
C closure from the CNN stderr lines. Drift: OLS slope over 150-199. Identity: A vs section 53 N2_T_TFD_B (every common
yearly variable and monthly NETNMIN bitwise over 200 years; RHSOM/NIMMOB: A 12-month sums vs TFD_B yearly). -> dataN2/an54.json"""
import json, re
from pathlib import Path
import numpy as np, netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
src = (T / "src/norg/an_ng.py").read_text(); exec(src[:src.index("\nR = {")])
TG = json.load(open(T / "dataN2/an46.json"))["targets"]; P7 = slice(0, 7)
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; NY = 200; Y0, Y1 = 150, 200; WIN = [10, 11, 0, 1, 2, 3]
def raw(d, v, res="yearly"):
    with nc.Dataset(d / f"output/{v}_{res}_sp.nc") as f:
        x = f.variables[v]; x.set_auto_mask(False); a = np.array(x[:], float)[..., 0, 0]; a = np.where((np.abs(a) > 1e20) | (a <= -9990.0), np.nan, a); return a, x.dimensions
def col(a, n): return np.nansum(a[:n].reshape(n, -1), 1) if a.ndim > 1 else a[:n]
def summary(d):
    t = (d / "run.log").read_text(errors="ignore"); g = re.search(r"veg_giveups_pft=([\d,]+)", t); s = re.search(r"soil_safetynet_events=(\d+)", t); v = re.search(r"veg_integrator_giveups=(\d+)", t)
    return [int(x) for x in g.group(1).split(",")][:7], int(s.group(1)), int(v.group(1)), ("EXIT=0" in t)
def cnn(d):
    K = ("strncut", "nneut", "crem", "cres", "gres"); a = {k: np.full((NY, 7), np.nan) for k in K}
    for l in (d / "run.log").read_text(errors="ignore").splitlines():
        if l.startswith("CNN y="):
            f = dict(x.split("=") for x in l.split()[1:]); y, ip = int(f["y"]) - 1, int(f["ip"])
            if 0 <= y < NY and ip < 7:
                for k in K: a[k][y, ip] = float(f[k])
            if f["have0"] == "0": a["cres"][y, ip] = np.nan
    return a
slope = lambda s: float(np.polyfit(np.arange(Y0, Y1), np.asarray(s)[Y0:Y1], 1)[0])
def run(name):
    d = S2 / name; m = lambda a: np.nanmean(a[Y0:Y1], 0)
    with nc.Dataset(d / "output/restart-sp.nc") as f: C2N = np.array(f.variables["vegC2N"][0, 0, :, :7], float)
    yv = lambda v: raw(d, v)[0][:NY]; cv = lambda v: col(raw(d, v)[0], NY)
    C, N, NPP, NRS = (yv(v)[:, :, P7] for v in ("VEGC", "VEGNSTR", "NPP", "NRESORB")); UST = yv("NUPTAKEST")[:, :, P7]
    ULAB, UORG, GPP, INNPP, RG, RM = (yv(v)[:, P7] for v in ("NUPTAKELAB", "NUPTAKEORG", "GPP", "INNPP", "RG", "RM"))
    def mon(v):
        a = raw(d, v, "monthly")[0][:NY * 12]; return (np.nansum(a.reshape(NY * 12, -1), 1) if a.ndim > 1 else a).reshape(NY, 12)
    nm = mon("NETNMIN"); rhm = mon("RHSOM"); imm = mon("NIMMOB")
    NM = nm.sum(1); WS = nm[:, WIN].sum(1)
    soil = {v: cv(v) for v in ("SHLWC", "DEEPC", "MINEC", "SOMRAWC", "SOMA", "SOMPR", "SOMCR", "DEADC", "DWDC", "RHDWD", "ORGN", "AVLN")}
    soil["RHSOM"] = rhm.sum(1); soil["NIMMOB"] = imm.sum(1)
    SOC = soil["SOMRAWC"] + soil["SOMA"] + soil["SOMPR"] + soil["SOMCR"]; VT = C.sum((1, 2)); NPPT = NPP.sum((1, 2))
    cres = np.diff(VT + soil["DEADC"] + soil["DWDC"] + SOC) - (NPPT - soil["RHSOM"] - soil["RHDWD"])[1:]
    g = lambda v: raw(d, v)[0][:NY]
    st = g("VEGNTOT") + col(raw(d, "ORGN")[0], NY) + col(raw(d, "AVLN")[0], NY) + g("DEADN") + g("DWDN"); nres = np.diff(st) - (g("NINPUT") - g("NLOST"))[1:]
    Dd = debt(d / "run.log"); G, ss, vg, ok = summary(d); X = cnn(d)
    Cm, Nm, NPPm = m(C), m(N), m(NPP); npt = NPPm.sum(0); CN = np.where(Nm > 0, Cm / np.where(Nm > 0, Nm, 1), np.nan)
    rat = np.where((C2N > 0) & np.isfinite(CN), CN / np.where(C2N > 0, C2N, 1), np.nan)
    NO = norgl(d / "run.log"); num = den = 0.0
    for ip in (1, 2):
        if ip in NO: v = NO[ip][Y0:Y1]; num += (v[:, 0] - v[:, 2]).sum(); den += v[:, 3].sum()
    up = m(UST).sum(0) + m(ULAB)
    sm = {k: float(np.mean(v[Y0:Y1])) for k, v in soil.items()}; sm["SOC_pools"] = float(np.mean(SOC[Y0:Y1])); sm["SOC_layers"] = sm["SHLWC"] + sm["DEEPC"] + sm["MINEC"]
    drift = {"SOC_pools": slope(SOC), "MINEC": slope(soil["MINEC"]), "DEEPC": slope(soil["DEEPC"]), "SHLWC": slope(soil["SHLWC"]), "SOMCR": slope(soil["SOMCR"]),
             "ORGN": slope(soil["ORGN"]), "AVLN": slope(soil["AVLN"]), "VEGC": slope(VT), "NETNMIN": slope(NM), "NPP": slope(NPPT),
             "sphag_ratio": slope(C[:, 0, 6] / N[:, 0, 6] / C2N[0, 6]), "VEGNSTR": slope(N.sum((1, 2)))}
    return dict(run=name, completed=ok, C=Cm.tolist(), N=Nm.tolist(), CN=CN.tolist(), c2neven=C2N.tolist(), ratio=rat.tolist(), NPP_pft=npt.tolist(), GPP_pft=m(GPP).tolist(),
                uptake_pft=up.tolist(), uptake_org_pft=m(UORG).tolist(), NPP_tot=float(npt.sum()), GPP_tot=float(m(GPP).sum()), VEGC_tot=float(Cm.sum()),
                NETNMIN=float(np.mean(NM[Y0:Y1])), NETNMIN_winter=float(np.mean(WS[Y0:Y1])), NETNMIN_winter_share=float(np.mean(WS[Y0:Y1]) / np.mean(NM[Y0:Y1])),
                NETNMIN_monthly=np.mean(nm[Y0:Y1], 0).tolist(), RHSOM_monthly=np.mean(rhm[Y0:Y1], 0).tolist(), NIMMOB_monthly=np.mean(imm[Y0:Y1], 0).tolist(),
                RH_winter=float(np.mean(rhm[Y0:Y1][:, WIN].sum(1))), RH_winter_share=float(np.mean(rhm[Y0:Y1][:, WIN].sum(1)) / np.mean(rhm[Y0:Y1].sum(1))),
                NIMMOB=float(np.mean(imm[Y0:Y1].sum(1))), GROSSMIN_est=float(np.mean(NM[Y0:Y1]) + np.mean(imm[Y0:Y1].sum(1))), RHSOM_series=rhm.sum(1).tolist(), NETNMIN_series=NM.tolist(), uptake=float(up.sum()), NUPTAKEORG=float(m(UORG).sum()),
                org_share_gram=num / den if den > 0 else None, soil=sm, RH=sm["RHSOM"] + sm["RHDWD"], Nres_max=float(np.abs(nres).max()), Nres_last50=float(np.abs(nres[-50:]).max()),
                Cres_eco_max=float(np.abs(cres).max()), Cres_eco_last50=float(np.abs(cres[-50:]).max()), Cres_veg_max=float(np.nanmax(np.abs(X["cres"][1:]))),
                gres_max=float(np.nanmax(np.abs(X["gres"]))), giveups_pft=G, veg_giveups=vg, soil_safetynet=ss,
                debt_end_pft={ip: float(v[min(NY, len(v)) - 1]) for ip, v in Dd.items()}, debt_max={ip: float(max(v[:NY])) for ip, v in Dd.items()},
                cnn_tot={k: float(np.nansum(np.nanmean(X[k][Y0:Y1], 0))) for k in ("strncut", "nneut", "crem")}, drift=drift,
                series={"SOC_pools": SOC.tolist(), "MINEC": soil["MINEC"].tolist(), "DEEPC": soil["DEEPC"].tolist(), "SHLWC": soil["SHLWC"].tolist(), "NPP_tot": NPPT.tolist(),
                        "RH": (soil["RHSOM"] + soil["RHDWD"]).tolist(), "AVLN": soil["AVLN"].tolist(), "uptake": (UST.sum((1, 2)) + ULAB.sum(1)).tolist()})
A = run("N2_T_RHF_A"); B = run("N2_T_RHF_B")
idn = {"files": [], "vars": 0, "differing": []}; da, db = S2 / "N2_T_RHF_A/output", S2 / "N2_T_TFD_B/output"
for f in sorted(set(p.name for p in da.glob("*_sp.nc") if "restart" not in p.name and "run_status" not in p.name) & set(p.name for p in db.glob("*_sp.nc"))):
    with nc.Dataset(da / f) as x, nc.Dataset(db / f) as y:
        idn["files"].append(f)
        for v in sorted(set(x.variables) & set(y.variables)):
            a = x.variables[v]; b = y.variables[v]; a.set_auto_mask(False); b.set_auto_mask(False); aa = np.asarray(a[:]); bb = np.asarray(b[:]); idn["vars"] += 1
            if not (aa.shape == bb.shape and aa.dtype == bb.dtype and aa.tobytes() == bb.tobytes()): idn["differing"].append(f"{f}:{v}")
for v in ("RHSOM", "NIMMOB"):
    with nc.Dataset(da / f"{v}_monthly_sp.nc") as x: a = np.asarray(x.variables[v][:], float)[:NY * 12, 0, 0].reshape(NY, 12).sum(1)
    b = col(raw(db.parent, v)[0], NY); idn[f"{v}_A_monthly_sum_vs_TFD_B_yearly"] = dict(max_abs=float(np.abs(a - b).max()), max_rel=float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-12))))
with open(T / "sites2/N2_T_TFD_B/run.log", errors="ignore") as f: lb = [l for l in f if l.startswith("CNN y=")]
with open(T / "sites2/N2_T_RHF_A/run.log", errors="ignore") as f: la = [l for l in f if l.startswith("CNN y=")]
idn["CNN_stderr_lines_identical"] = (la == lb); idn["CNN_lines"] = len(la)
O = dict(A=A, B=B, ident_A_vs_s53_TFD_B=idn, last50=[Y0, Y1 - 1], winter_months="Nov-Apr", netmin_target=0.42, netmin_band=[0.3, 0.9], targets=TG)
(T / "dataN2/an54.json").write_text(json.dumps(O) + "\n")
fm = lambda x: "  ".join(f"{v:9.4f}" if v is not None and np.isfinite(v) else "      nan" for v in x)
print("identity A vs s53 TFD_B:", len(idn["files"]), "files", idn["vars"], "vars, differing:", idn["differing"], idn["RHSOM_A_monthly_sum_vs_TFD_B_yearly"], idn["NIMMOB_A_monthly_sum_vs_TFD_B_yearly"], "CNN lines identical", idn["CNN_stderr_lines_identical"], idn["CNN_lines"])
for R in (A, B):
    print(f"\n===== {R['run']} completed={R['completed']}"); print("PFT            ", "  ".join(f"{p:>9s}" for p in PFT))
    for j, pn in ((0, "leaf"), (2, "root")):
        for key in ("C", "N", "ratio"): print(f"{key[:10]:10s} {pn:4s}", fm(R[key][j]))
    for key in ("NPP_pft", "GPP_pft", "uptake_pft", "uptake_org_pft"): print(f"{key[:15]:15s}", fm(R[key]))
    print("netmin monthly ", fm(R["NETNMIN_monthly"])); print("RHSOM monthly  ", fm(R["RHSOM_monthly"])); print("NIMMOB monthly ", fm(R["NIMMOB_monthly"]))
    for k in ("NPP_tot", "GPP_tot", "VEGC_tot", "NETNMIN", "NETNMIN_winter", "NETNMIN_winter_share", "NIMMOB", "GROSSMIN_est", "RH_winter", "RH_winter_share", "uptake", "NUPTAKEORG", "org_share_gram", "RH", "soil", "Nres_max", "Nres_last50",
              "Cres_eco_max", "Cres_eco_last50", "Cres_veg_max", "gres_max", "giveups_pft", "veg_giveups", "soil_safetynet", "debt_end_pft", "debt_max", "cnn_tot", "drift"):
        print(f"  {k}: {R.get(k)}")
