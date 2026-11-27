#!/usr/bin/env python3
"""Section 52 analysis (read-only on outputs): K3P2 pair on the section 50 B config (cnevena-0 parameter copy, mode 3 +
NORG + conserve 2, veg_rm_n_release 1), A n_cut_cn_neutral 0, B 1 (binP29CNN), 200 sp years, yearly-only outputs.
Years 150-199. Demand C:N from each run's own restart-sp.nc (vegC2N; with cnevena 0 state-independent). Give-ups and
soil safety net from the end-of-run summaries. N closure as section 50 (yearly d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) -
(NINPUT-NLOST) - d(debt)). CNN stderr lines (CNN_DIAG=1 in both): per PFT and year the structural N the post-hoc cut
removed (strncut), the N whose growth C was removed (nneut, B only), the C removed (crem), the vegetation C closure
cres = dC_veg - (NPP - litterfall C - moss death C) and gres = GPP - RM - RG - NPP. Extra identity: A (new binary,
switch 0) vs section 50 VRN_B (binP29VRN) over the 128 years VRN_B completed. -> dataN2/an52.json"""
import json, re
from pathlib import Path
import numpy as np, netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
src = (T / "src/norg/an_ng.py").read_text(); exec(src[:src.index("\nR = {")])
TG = json.load(open(T / "dataN2/an46.json"))["targets"]; P7 = slice(0, 7)
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]
def raw(d, v, res="yearly"):
    with nc.Dataset(d / f"output/{v}_{res}_sp.nc") as f:
        x = f.variables[v]; x.set_auto_mask(False); a = np.array(x[:], float)[..., 0, 0]; a = np.where((np.abs(a) > 1e20) | (a <= -9990.0), np.nan, a); return a, x.dimensions
NY = 200; Y0, Y1 = 150, 200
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
    with nc.Dataset(d / "output/restart-sp.nc") as f: C2N = np.array(f.variables["vegC2N"][0, 0, :, :7], float)
    yv = lambda v: raw(d, v)[0][:NY]
    C, N, NPP, NRS = (yv(v)[:, :, P7] for v in ("VEGC", "VEGNSTR", "NPP", "NRESORB")); UST = yv("NUPTAKEST")[:, :, P7]
    ULAB, UORG, GPP, INNPP, RG, RM = (yv(v)[:, P7] for v in ("NUPTAKELAB", "NUPTAKEORG", "GPP", "INNPP", "RG", "RM"))
    Cm, Nm, NPPm = m(C), m(N), m(NPP); npt = NPPm.sum(0); CN = np.where(Nm > 0, Cm / np.where(Nm > 0, Nm, 1), np.nan)
    rat = np.where((C2N > 0) & np.isfinite(CN), CN / np.where(C2N > 0, C2N, 1), np.nan)
    res, D = closure(d); G, soil, vg, ok = summary(d); X = cnn(d)
    NO = norgl(d / "run.log"); num = den = 0.0
    for ip in (1, 2):
        if ip in NO: v = NO[ip][Y0:Y1]; num += (v[:, 0] - v[:, 2]).sum(); den += v[:, 3].sum()
    up = m(UST).sum(0) + m(ULAB)
    return dict(run=name, years=[Y0, Y1 - 1], completed=ok, C=Cm.tolist(), N=Nm.tolist(), CN=CN.tolist(), c2neven=C2N.tolist(), ratio=rat.tolist(),
                NPP_part=NPPm.tolist(), NPP_pft=npt.tolist(), GPP_pft=m(GPP).tolist(), INNPP_pft=m(INNPP).tolist(), RG_pft=m(RG).tolist(), RM_pft=m(RM).tolist(),
                uptake_pft=up.tolist(), uptake_org_pft=m(UORG).tolist(), nresorb_part=m(NRS).tolist(),
                NPP_tot=float(npt.sum()), GPP_tot=float(m(GPP).sum()), VEGC_tot=float(Cm.sum()), VEGNSTR_tot=float(Nm.sum()),
                NETNMIN=float(np.nanmean(np.nansum(raw(d, "NETNMIN")[0][Y0:Y1].reshape(50, -1), 1))), uptake=float(up.sum()), NUPTAKEORG=float(m(UORG).sum()),
                org_share_gram=num / den if den > 0 else None, Nres_series=res.tolist(), Nres_max=float(np.abs(res).max()), Nres_last50_absmax=float(np.abs(res[-50:]).max()),
                giveups_pft=G, veg_giveups=vg, soil_safetynet=soil, debt_end_pft={ip: float(v[min(NY, len(v)) - 1]) for ip, v in D.items()},
                debt_max={ip: float(max(v[:NY])) for ip, v in D.items()},
                cnn={k: np.nanmean(v[Y0:Y1], 0).tolist() for k, v in X.items()}, cnn_series_sphag={k: v[:, 6].tolist() for k, v in X.items()},
                cnn_tot={k: float(np.nansum(np.nanmean(v[Y0:Y1], 0))) for k, v in X.items() if k in ("strncut", "nneut", "crem")},
                cres_absmax=float(np.nanmax(np.abs(X["cres"][1:]))), gres_absmax=float(np.nanmax(np.abs(X["gres"]))),
                series={"sphag_ratio": (C[:, 0, 6] / N[:, 0, 6] / C2N[0, 6]).tolist(), "sedge_leaf_ratio": (C[:, 0, 1] / N[:, 0, 1] / C2N[0, 1]).tolist(),
                        "sedge_root_CN": (C[:, 2, 1] / N[:, 2, 1]).tolist(), "NPP_tot": NPP.sum((1, 2)).tolist(), "sphag_C": C[:, 0, 6].tolist()})
A = run("N2_T_CNN_A"); B = run("N2_T_CNN_B")
# identity: A (binP29CNN, n_cut_cn_neutral 0) vs section 50 VRN_B (binP29VRN) over VRN_B's 128 complete years
NV = 128; idn = {"files": [], "vars": 0, "differing": [], "years": NV}; da, db = S2 / "N2_T_CNN_A/output", S2 / "N2_T_VRN_B/output"
for f in sorted(set(p.name for p in da.glob("*_yearly_sp.nc")) & set(p.name for p in db.glob("*_yearly_sp.nc"))):
    with nc.Dataset(da / f) as x, nc.Dataset(db / f) as y:
        idn["files"].append(f)
        for v in sorted(set(x.variables) & set(y.variables)):
            a = x.variables[v]; b = y.variables[v]; a.set_auto_mask(False); b.set_auto_mask(False); aa = np.asarray(a[:]); bb = np.asarray(b[:]); idn["vars"] += 1
            if "time" in a.dimensions and a.dimensions[0] == "time": aa, bb = aa[:NV], bb[:NV]
            if not (aa.shape == bb.shape and aa.dtype == bb.dtype and aa.tobytes() == bb.tobytes()): idn["differing"].append(f"{f}:{v}")
part = {}
for v, kind in (("VEGC", "state"), ("VEGNSTR", "state"), ("NPP", "flux"), ("NRESORB", "flux")):
    mo, dm = raw(db.parent, v, "monthly"); mo = mo[:NV * 12, :, P7].reshape(NV, 12, 3, 7); yB = mo[:, 11] if kind == "state" else mo.sum(1)
    yA = raw(da.parent, v)[0][:NV, :, P7]
    part[v] = dict(bitwise=bool(np.array_equal(yA, yB)), max_abs=float(np.nanmax(np.abs(yA - yB))), max_rel=float(np.nanmax(np.abs(yA - yB) / np.maximum(np.abs(yB), 1e-12))))
idn["per_part_vs_VRN_B_monthly"] = part
if "NETNMIN_yearly_sp.nc:NETNMIN" in idn["differing"]:
    a = np.nansum(raw(da.parent, "NETNMIN")[0][:NV].reshape(NV, -1), 1); b = np.nansum(raw(db.parent, "NETNMIN")[0][:NV].reshape(NV, -1), 1); idn["NETNMIN_colsum_maxabs"] = float(np.abs(a - b).max())
gate = dict(sedge_leaf_ratio_A=A["ratio"][0][1], sedge_leaf_ratio_B=B["ratio"][0][1], sedge_leaf_within_20pct=bool(abs(B["ratio"][0][1] - 1) <= 0.2),
            sedge_root_CN_change=B["CN"][2][1] / A["CN"][2][1] - 1, root_change_lt_5pct=bool(abs(B["CN"][2][1] / A["CN"][2][1] - 1) < 0.05),
            sphag_ratio_A=A["ratio"][0][6], sphag_ratio_B=B["ratio"][0][6], sphag_within_20pct=bool(abs(B["ratio"][0][6] - 1) <= 0.2),
            Nres_max_A=A["Nres_max"], Nres_max_B=B["Nres_max"], Nres_ok=bool(B["Nres_max"] <= 1e-4),
            giveups_A=A["giveups_pft"], giveups_B=B["giveups_pft"], soil_A=A["soil_safetynet"], soil_B=B["soil_safetynet"],
            no_new_giveups=bool(sum(B["giveups_pft"]) <= sum(A["giveups_pft"]) and B["soil_safetynet"] <= A["soil_safetynet"]),
            both_completed_200=bool(A["completed"] and B["completed"]))
gate["PASS"] = bool(gate["sedge_leaf_within_20pct"] and gate["root_change_lt_5pct"] and gate["Nres_ok"] and gate["no_new_giveups"] and gate["both_completed_200"])
O = dict(A=A, B=B, gate=gate, ident_A_vs_s50_VRN_B=idn, last50=[Y0, Y1 - 1], targets=TG)
(T / "dataN2/an52.json").write_text(json.dumps(O) + "\n")
fm = lambda x: "  ".join(f"{v:9.4f}" if v is not None and np.isfinite(v) else "      nan" for v in x)
print("identity A vs s50 VRN_B (years 0-127):", len(idn["files"]), "files", idn["vars"], "vars, differing:", idn["differing"], idn.get("NETNMIN_colsum_maxabs"))
print("  per-part:", json.dumps(part)); print("GATE", json.dumps(gate))
for R in (A, B):
    print(f"\n===== {R['run']} completed={R['completed']}"); print("PFT            ", "  ".join(f"{p:>9s}" for p in PFT))
    for j, pn in ((0, "leaf"), (2, "root")):
        for key in ("C", "N", "CN", "c2neven", "ratio", "NPP_part", "nresorb_part"): print(f"{key[:10]:10s} {pn:4s}", fm(R[key][j]))
    for key in ("NPP_pft", "GPP_pft", "INNPP_pft", "RG_pft", "RM_pft", "uptake_pft", "uptake_org_pft"): print(f"{key[:15]:15s}", fm(R[key]))
    for k in ("strncut", "nneut", "crem", "cres", "gres"): print(f"cnn {k:11s}", fm(R["cnn"][k]))
    for k in ("NPP_tot", "GPP_tot", "VEGC_tot", "VEGNSTR_tot", "NETNMIN", "uptake", "NUPTAKEORG", "org_share_gram", "Nres_max", "Nres_last50_absmax", "giveups_pft",
              "veg_giveups", "soil_safetynet", "debt_end_pft", "debt_max", "cnn_tot", "cres_absmax", "gres_absmax"):
        print(f"  {k}: {R.get(k)}")
print("targets", TG)
