#!/usr/bin/env python3
"""§82 WINTERN TRAP CHECK (existing output only, no model run): how much frozen-season RHSOM comes from layers that never thaw in the year (below the maximum thaw depth ALD)?
RHSOM is only output as a column total, so the per-layer frozen respiration is RECONSTRUCTED from the layered pools (SOMRAWC, SOMA, SOMPR, SOMCR, yearly), the layer monthly T (TLAYER) and the as-written rate law for a fully frozen layer (Soil_Bgc::deltac with thawfrac_decomp 1):
 R_il,mon ~ s * sum_p kdc_p * C_p,il * rhmoistfrozen * rhq10^(ts/10)   for ts<0   (kdc = CMT06 calparbgc values, the litterfall-C:N layer factor of the kd is not output and is ignored)
s is fixed per arm so that the Nov-Apr reconstruction equals the Nov-Apr RHSOM column (these months are fully frozen); the fidelity check is the same ratio for Jan-Mar only and the implied s*12 (units).
Definition A: layer top depth >= ALD of the year (never inside the thawed zone). Definition B: monthly-mean TLAYER < 0 in all 12 months. Arms A (mode 1 off) FAM/IAM/BAM sp years 20-38 (calendar years). usage: an82trap.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
KD = dict(SOMRAWC=5.858717e-02, SOMA=1.814192e-02, SOMPR=8.735214e-04, SOMCR=1.294781e-06); RMF, Q10 = 0.1970639, 2.0
def A(site, v, kind): a = np.asarray(m.rd(site, v, kind, "sp"), dtype=float); return a.reshape(a.shape[0], -1)
R = {}
for k, na in (("F1", "FAM"), ("INITA", "IAM"), ("B6", "BAM")):
    s = f"N2_T_R80_{na}"; dz = A(s, "LAYERDZ", "yearly"); ty = A(s, "LAYERTYPE", "yearly"); ald = A(s, "ALD", "yearly")[:, 0]; ts = A(s, "TLAYER", "monthly"); rh = np.nan_to_num(A(s, "RHSOM", "monthly")).sum(1)
    P = {p: np.nan_to_num(A(s, p, "yearly")) for p in KD}; nl = dz.shape[1]
    Y = list(range(20, 39)); rec = np.zeros((len(Y), 12, nl)); tsm = np.zeros((len(Y), 12, nl)); topz = np.zeros((len(Y), nl)); never = np.zeros((len(Y), nl), bool); typ = np.zeros((len(Y), nl)); rhm = np.zeros((len(Y), 12))
    for i, y in enumerate(Y):
        d = np.nan_to_num(dz[y]); topz[i] = np.cumsum(d) - d; typ[i] = np.nan_to_num(ty[y]); tm = ts[12 * y:12 * y + 12]; tsm[i] = np.nan_to_num(tm, nan=0.0); rhm[i] = rh[12 * y:12 * y + 12]
        Ctot = sum(KD[p] * P[p][y] for p in KD)            # per layer
        fz = tsm[i] < 0; ef = RMF * Q10 ** (np.minimum(tsm[i], 0) / 10.0)
        rec[i] = np.where(fz, ef * Ctot[None, :], 0.0) * (d[None, :] > 0)
        never[i] = (topz[i] >= ald[y]) & (d > 0)
    nova = [10, 11, 0, 1, 2, 3]; sc = rhm[:, nova].sum() / rec[:, nova].sum(); q = np.array([0, 1, 2, 3])
    fid = rhm[:, [0, 1, 2]].sum() / (sc * rec[:, [0, 1, 2]].sum())
    recs = rec * sc; neverB = (tsm < 0).all(axis=1)
    def share(msk):   # msk (Y, layers) bool
        return float((recs * msk[:, None, :]).sum() / rhm.sum()), float((recs * msk[:, None, :]).sum() / recs.sum()), float((recs[:, nova] * msk[:, None, :]).sum() / rhm[:, nova].sum())
    sa, sb = share(never), share(neverB)
    bytype = {t: float((recs * (typ == t)[:, None, :]).sum() / recs.sum()) for t in (0, 1, 2, 3)}
    first = (never * (np.arange(nl)[None, :])).max(1)
    R[k] = dict(scale_s=float(sc), scale_s_times_12=float(sc * 12), fidelity_JanMar_rhsom_over_recon=float(fid), annual_RHSOM=float(rhm.sum() / len(Y)), frozen_layer_months_recon_over_RHSOM=float(recs.sum() / rhm.sum()),
                defA=dict(frac_of_annual_RHSOM=sa[0], frac_of_frozen_recon=sa[1], frac_of_NovApr_RHSOM=sa[2]), defB=dict(frac_of_annual_RHSOM=sb[0], frac_of_frozen_recon=sb[1], frac_of_NovApr_RHSOM=sb[2]),
                frozen_recon_share_by_layer_type=dict(moss=bytype[0], fibric=bytype[1], humic=bytype[2], mineral=bytype[3]), ALD_mean_m=float(ald[20:39].mean()), first_never_thaw_layer_mean_index=float(first.mean()),
                n_layers_total=int(((dz[20:39] > 0).sum(1)).mean()), mean_C_share_in_never_layers=float(np.mean([sum(P[p][y][never[i]].sum() for p in P) / sum(P[p][y].sum() for p in P) for i, y in enumerate(Y)])))
    v = R[k]; print(k, "s*12 %.3f fid(JanMar) %.3f | frozen recon/RHSOM %.3f | defA: annual %.3f frozenshare %.3f NovApr %.3f | defB: annual %.3f frozenshare %.3f | type shares %s | ALD %.2f m, layers %d, C share in never-layers %.3f" % (v["scale_s_times_12"], v["fidelity_JanMar_rhsom_over_recon"], v["frozen_layer_months_recon_over_RHSOM"], sa[0], sa[1], sa[2], sb[0], sb[1], {a: round(b, 3) for a, b in bytype.items()}, v["ALD_mean_m"], v["n_layers_total"], v["mean_C_share_in_never_layers"]))
json.dump(R, open(sys.argv[1], "w"), indent=1)
