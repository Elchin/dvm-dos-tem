#!/usr/bin/env python3
"""Section 48 analysis (read-only on outputs): K3P2 pair A (current CMT06 cnevena) vs B (CMT06 cnevena 0, param copy),
Toolik-prod sp200, last 50 years. Demand C:N: exact end-of-run c2neven from each run's OWN fresh restart-sp.nc (vegC2N);
co2 factor = B vegC2N / cnevenb (B has c2na = 0); A yearly demand C:N derived as (cnevenb + cnevena*EET/PET)*factor
with output EET/PET (cohort-level; the code passes ed->y_l2a, see notes). N closure/give-ups/debt via src/norg/an_ng.py
functions. Targets: pyddt CMT06 (dataN2/an46.json). -> dataN2/an48.json + printed tables."""
import json
from pathlib import Path
import numpy as np, netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2"; S2 = T / "sites2"
src = (T / "src/norg/an_ng.py").read_text(); exec(src[:src.index("\nR = {")])
TG = json.load(open(T / "dataN2/an46.json"))["targets"]; K = 50; P7 = slice(0, 7)
CNB = {"l": [50.73, 50.14, 50.06, 28.22, 47.39, 43.05, 66.09], "w": [66.44, 0, 0, 0, 0, 0, 0], "r": [53.71, 58.1, 58.1, 28.22, 0, 0, 0]}
CNA = [59.88086806, 56.42476956, 54.41223337, 28.22, 47.39, 43.05, 66.09]
CPART = {"l": [0.318, 0.187, 0.422, 0.385, 1, 1, 1], "w": [0.635, 0, 0, 0, 0, 0, 0], "r": [0.047, 0.813, 0.578, 0.615, 0, 0, 0]}
def raw(d, v):
    with nc.Dataset(d / f"output/{v}_yearly_sp.nc") as f:
        x = f.variables[v]; a = np.array(x[:], float)[..., 0, 0]; a = np.where(np.abs(a) > 1e20, np.nan, a); return a, x.dimensions
def pp(d, v):   # (time, part, pft) -> last-50 mean (part, pft[:7]) and series
    a, dm = raw(d, v); assert dm[1] == "pftpart" and dm[2] == "pft", dm; return a[:, :, P7]
def p_(d, v):
    a, dm = raw(d, v); assert dm[1] == "pft", dm; return a[:, P7]
def run(name):
    d = S2 / name; o = full(d, "sp"); m = lambda a: np.nanmean(a[-K:], 0)
    C = pp(d, "VEGC"); N = pp(d, "VEGNSTR"); NPP = pp(d, "NPP"); UST = pp(d, "NUPTAKEST"); NRS = pp(d, "NRESORB")
    GPP = p_(d, "GPP"); INNPP = p_(d, "INNPP"); RG = p_(d, "RG"); RM = p_(d, "RM"); ULAB = p_(d, "NUPTAKELAB"); UORG = p_(d, "NUPTAKEORG"); INU = p_(d, "INNUPTAKE")
    EET = raw(d, "EET")[0]; PET = raw(d, "PET")[0]; ratio = EET / PET
    nm, _ = raw(d, "NETNMIN"); lt, _ = raw(d, "LAYERTYPE"); dz, _ = raw(d, "LAYERDZ")
    org = np.nansum(np.where((lt == 1) | (lt == 2), nm, 0), 1); moss = np.nansum(np.where(lt == 0, nm, 0), 1); col = np.nansum(nm, 1)
    orgdz = np.nansum(np.where((lt == 1) | (lt == 2), dz, 0), 1)
    with nc.Dataset(d / "output/restart-sp.nc") as f: c2n = np.array(f.variables["vegC2N"][0, 0, :, :7], float)
    Cm, Nm, NPPm = m(C), m(N), m(NPP); npt = NPPm.sum(0)
    r = dict(run=name, C=Cm.tolist(), N=Nm.tolist(), CN=np.where(Nm > 0, Cm / np.where(Nm > 0, Nm, 1), np.nan).tolist(),
             NPP_part=NPPm.tolist(), NPP_pft=npt.tolist(), alloc=(NPPm / np.where(npt > 0, npt, 1)).tolist(), GPP_pft=m(GPP).tolist(), INNPP_pft=m(INNPP).tolist(),
             RG_pft=m(RG).tolist(), RM_pft=m(RM).tolist(), CUE_pft=(npt / np.where(m(GPP) > 0, m(GPP), 1)).tolist(),
             uptake_pft=(m(UST).sum(0) + m(ULAB)).tolist(), uptake_st_part=m(UST).tolist(), uptake_lab_pft=m(ULAB).tolist(), uptake_org_pft=m(UORG).tolist(),
             innuptake_pft=m(INU).tolist(), nresorb_part=m(NRS).tolist(), EET=float(m(EET)), PET=float(m(PET)), EETPET=float(m(ratio)), EETPET_series=ratio.tolist(),
             c2neven_end=c2n.tolist(), netmin_col=float(m(col)), netmin_org=float(m(org)), netmin_moss=float(m(moss)), org_dz=float(m(orgdz)),
             netmin_col_vs_output=float(np.nanmax(np.abs(col - rd(d, "NETNMIN", "sp")))),
             NPP_tot=float(npt.sum()), GPP_tot=float(m(GPP).sum()), VEGC_tot=float(Cm.sum()), VEGNSTR_tot=float(Nm.sum()))
    for k in ("Nres_mean", "Nres_max", "Nres_corr_mean", "Nres_corr_max", "veg_giveups", "soil_giveups", "veg_giveups_pft", "ndebt_end_pft", "flagged_pft",
              "flags_total", "debt_end_total", "org_share_gram", "org_share_pft", "repay_last50_pft", "bf_last50_pft", "NETNMIN", "uptake", "NUPTAKEORG", "AVLN_end",
              "ORGN_end", "VEGNTOT_end", "VEGC_end", "VEGNTOT", "NPP", "GPP", "NIMMOB", "NLOST", "NINPUT", "warnings", "exit", "norg_cum_pft"):
        if k in o: r[k] = o[k]
    r["debt_last50_mean_pft"] = {ip: float(np.mean(v[-K:])) for ip, v in o.get("debt", {}).items()}
    r["Nres_corr_last50_absmax"] = float(np.abs(np.array(o["Nres_corr_series"])[-K:]).max()) if "Nres_corr_series" in o else None
    return r, C, N, NPP, ratio
A, CA, NA, PA, rA = run("N2_T_CNV_A"); B, CB, NB, PB, rB = run("N2_T_CNV_B")
fac = np.array(B["c2neven_end"]) / np.where(np.array([CNB["l"], CNB["w"], CNB["r"]]) > 0, np.array([CNB["l"], CNB["w"], CNB["r"]]), np.nan)
f = float(np.nanmedian(fac)); cnb = np.array([CNB["l"], CNB["w"], CNB["r"]]); cna = np.array(CNA)
dA = (cnb + cna[None, :] * A["EETPET"]) * f; dB = cnb * f
A["demand_CN_derived_last50"] = np.where(cnb > 0, dA, np.nan).tolist(); B["demand_CN_derived_last50"] = np.where(cnb > 0, dB, np.nan).tolist()
A["demand_CN_end_check"] = np.where(cnb > 0, (cnb + cna[None, :] * rA[-1]) * f, np.nan).tolist()
# whole-plant demand C:N (NPP-weighted)
for R, dd in ((A, dA), (B, dB)):
    al = np.array(R["alloc"]); R["demand_CN_wholeplant"] = [float(1 / np.nansum(np.where(cnb[:, i] > 0, al[:, i] / dd[:, i], 0))) if al[:, i].sum() > 0 else None for i in range(7)]
tw = [1 / sum(CPART[p][i] / CNB[p][i] for p in "lwr" if CNB[p][i] > 0) for i in range(7)]
# identity: A vs section 45 CS2_K3P2 (same config, spec copy differs)
cs = S2 / "N2_T_CS2_K3P2"; idn = {v: float(np.nanmax(np.abs(rd(S2 / "N2_T_CNV_A", v, "sp") - rd(cs, v, "sp")))) for v in ("VEGC", "NPP", "NETNMIN", "ORGN", "AVLN", "VEGNTOT", "NUPTAKEORG")}
O = dict(A=A, B=B, co2_factor=f, co2_factor_spread=[float(np.nanmin(fac)), float(np.nanmax(fac))], targets=TG, target_CN_b=CNB, target_wholeplant_CN=tw, cpart=CPART, ident_A_vs_CS2=idn)
(T / "dataN2/an48.json").write_text(json.dumps(O) + "\n")
PFT = ["Decid", "Sedge", "Grass", "Forb", "Lichen", "Feather", "Sphag"]; PART = "leaf stem root".split()
fm = lambda x: "  ".join(f"{v:8.3f}" if v is not None and np.isfinite(v) else "     nan" for v in x)
print("co2 factor", f, O["co2_factor_spread"], "| identity A vs CS2_K3P2 maxabs:", idn)
for R in (A, B):
    print(f"\n===== {R['run']}  EET/PET {R['EETPET']:.4f}  exit {R.get('exit')}")
    print("PFT       ", "  ".join(f"{p:>8s}" for p in PFT))
    for j, pn in enumerate(PART):
        for key in ("C", "N", "CN", "alloc", "demand_CN_derived_last50", "c2neven_end"):
            print(f"{key[:14]:14s} {pn:4s}", fm(R[key][j]))
    for key in ("demand_CN_wholeplant", "NPP_pft", "GPP_pft", "INNPP_pft", "CUE_pft", "uptake_pft", "uptake_org_pft", "innuptake_pft"):
        print(f"{key[:19]:19s}", fm(R[key]))
    for k in ("NPP_tot", "GPP_tot", "VEGC_tot", "VEGNSTR_tot", "netmin_col", "netmin_org", "netmin_moss", "org_dz", "netmin_col_vs_output", "NETNMIN", "uptake", "NUPTAKEORG",
              "org_share_gram", "org_share_pft", "Nres_mean", "Nres_max", "Nres_corr_mean", "Nres_corr_max", "Nres_corr_last50_absmax", "veg_giveups", "soil_giveups",
              "veg_giveups_pft", "ndebt_end_pft", "flagged_pft", "flags_total", "debt_end_total", "debt_last50_mean_pft", "repay_last50_pft", "bf_last50_pft",
              "AVLN_end", "ORGN_end", "VEGNTOT_end", "VEGC_end", "warnings", "NIMMOB", "NLOST", "NINPUT"):
        print(f"  {k}: {R.get(k)}")
print("\ntarget whole-plant C:N", fm(tw)); print("targets", TG)
