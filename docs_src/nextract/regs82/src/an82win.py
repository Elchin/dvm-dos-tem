#!/usr/bin/env python3
"""§82 WINTERN expected-magnitude illustration (existing output only; NOT a model result): winter (frozen layer-month) gross/net N that an 'N follows C' scheme would add in the bag layers L1-5 (il<5), for the A arms (FAM/IAM/BAM sp years 20-38, calendar years).
Per layer il<5: frozen respired C is reconstructed as in an82trap.py (layered pools x kdc x rhmoistfrozen x rhq10(ts), scaled to the Nov-Apr RHSOM column); the layer's own thaw-season ratios from bageq_layer.csv (gross_eff/rh, immob_eff/rh, net_raw/rh over the same years, rh>0 months) are applied to that C
(= the same N formula with the same N:C and the same microbial demand: the frozen immobilisation = the thaw-season demand per C respired, which is the V1 assumption to be tested). usage: an82win.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
KD = dict(SOMRAWC=5.858717e-02, SOMA=1.814192e-02, SOMPR=8.735214e-04, SOMCR=1.294781e-06); RMF, Q10 = 0.1970639, 2.0
def A(site, v, kind): a = np.asarray(m.rd(site, v, kind, "sp"), dtype=float); return a.reshape(a.shape[0], -1)
R = {}
for k, na in (("F1", "FAM"), ("INITA", "IAM"), ("B6", "BAM")):
    s = f"N2_T_R80_{na}"; dz = A(s, "LAYERDZ", "yearly"); ald = A(s, "ALD", "yearly")[:, 0]; ts = A(s, "TLAYER", "monthly"); rh = np.nan_to_num(A(s, "RHSOM", "monthly")).sum(1); P = {p: np.nan_to_num(A(s, p, "yearly")) for p in KD}; nl = dz.shape[1]
    Y = list(range(20, 39)); rec = np.zeros((len(Y), 12, nl)); rhm = np.zeros((len(Y), 12)); topz = np.zeros((len(Y), nl))
    for i, y in enumerate(Y):
        d = np.nan_to_num(dz[y]); topz[i] = np.cumsum(d) - d; tm = np.nan_to_num(ts[12 * y:12 * y + 12]); rhm[i] = rh[12 * y:12 * y + 12]
        Ct = sum(KD[p] * P[p][y] for p in KD); rec[i] = np.where(tm < 0, RMF * Q10 ** (np.minimum(tm, 0) / 10.0) * Ct[None, :], 0.0) * (d[None, :] > 0)
    nova = [10, 11, 0, 1, 2, 3]; sc = rhm[:, nova].sum() / rec[:, nova].sum(); rec *= sc
    d = pd.read_csv(Path.home() / f"tem-dev/hg_t2/sites2/{s}/output/bageq_layer.csv"); d = d[(d.yr >= 20) & (d.yr <= 38) & (d.il < 5)]
    g = d.groupby("il")[["gross_eff", "immob_eff", "net_raw", "gross_plain", "rh"]].sum(); ratio = g.div(g.rh.replace(0, np.nan), axis=0).fillna(0)
    Cfz = rec[:, :, :5].sum(axis=(0, 1)) / len(Y)                       # frozen respired C per layer, g C m-2 yr-1
    gross_eff = float((Cfz * ratio.gross_eff.reindex(range(5)).fillna(0).values).sum()); immob_eff = float((Cfz * ratio.immob_eff.reindex(range(5)).fillna(0).values).sum()); net = float((Cfz * ratio.net_raw.reindex(range(5)).fillna(0).values).sum())
    thaw_net = float(g.net_raw.sum() / len(Y)); thaw_gross = float(g.gross_eff.sum() / len(Y)); thaw_rh = float(g.rh.sum() / len(Y))
    seas_all = float(((topz < ald[20:39, None]) & (np.arange(nl)[None, :] < 5)).all())  # are all 5 bag layers above the max thaw depth in every year?
    R[k] = dict(frozen_C_in_L1_5_gC_yr=float(Cfz.sum()), thawed_rh_seen_L1_5_gC_yr=thaw_rh, frozen_over_thawed_C_L1_5=float(Cfz.sum() / thaw_rh), per_layer_frozen_C=Cfz.round(2).tolist(),
                winter_gross_eff_L1_5=gross_eff, winter_immob_eff_L1_5=immob_eff, winter_net_L1_5_if_demand_per_C_equals_thaw=net, thaw_season_net_raw_L1_5=thaw_net, thaw_season_gross_eff_L1_5=thaw_gross,
                sum_thaw_plus_winter_net=thaw_net + net, over_obs_0p42=(thaw_net + net) / 0.42, winter_net_if_immob_zero_max_release=gross_eff, all_bag_layers_above_ALD_every_year=bool(seas_all), ALD_min_year_m=float(ald[20:39].min()),
                layer_top_z_m=[round(float(x), 3) for x in topz[:, :6].mean(0)])
    v = R[k]; print(k, "frozen C in L1-5 %.1f gC/yr (%.2f of thawed rh seen %.1f) | winter gross_eff %.3f immob_eff %.3f net(V1 demand=thaw) %.3f | max release (immob 0) %.3f | thaw-season net_raw %.3f -> total %.3f (%.2f of 0.42) | bag layers above ALD every yr %s (ALD min %.2f m)" % (v["frozen_C_in_L1_5_gC_yr"], v["frozen_over_thawed_C_L1_5"], thaw_rh, gross_eff, immob_eff, net, gross_eff, thaw_net, thaw_net + net, (thaw_net + net) / 0.42, seas_all, v["ALD_min_year_m"]))
json.dump(R, open(sys.argv[1], "w"), indent=1)
