#!/usr/bin/env python3
"""§81 WINTERMIN supplement on EXISTING §80 output (A arms, sp y21-39): N:C of the decomposing C (gross_plain / rh, thawed share), C respired with no N flux (RHSOM output minus the thawed-share rh), and the order of magnitude of the N that would be mineralised
if that frozen-season C carried N at the thawed-season N:C (an UPPER-BOUND illustration of what Shaver's winter mineralisation implies; not a model result). usage: an81w.py OUT.json"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
S2 = Path.home() / "tem-dev/hg_t2/sites2"; W0, W1 = 20, 38; R = {}
for k, na in (("F1", "FAM"), ("INITA", "IAM"), ("B6", "BAM")):
    d = pd.read_csv(S2 / f"N2_T_R80_{na}/output/bageq_layer.csv"); d["wy"] = np.where(d.m >= 7, d.yr, d.yr - 1); d = d[(d.wy >= W0) & (d.wy <= W1)]
    rhs = np.nan_to_num(m.rd(f"N2_T_R80_{na}", "RHSOM", "monthly", "sp")); rhs = rhs.reshape(rhs.shape[0], -1).sum(1).reshape(-1, 12)[W0 + 1:W1 + 1]; rh_ann = float(rhs.sum(1).mean())
    r = {}
    for nm, sel in (("L1_5", d.il < 5), ("all_layers", d.il >= 0), ("humic", (d.type == 2) & (d.il < 5))):
        s = d[sel].groupby("wy")[["gross_plain", "immob_plain", "gross_eff", "rh"]].sum().mean(); r[nm] = dict(gross_plain=float(s.gross_plain), rh_thawed_share=float(s.rh), NC_gross_over_rh=float(s.gross_plain / s.rh), NC_gross_eff_over_rh=float(s.gross_eff / s.rh))
    rhs_nov_apr = float(rhs[:, [10, 11, 0, 1, 2, 3]].sum(1).mean()) if False else float(np.nansum(np.roll(rhs, 0, axis=1)[:, [10, 11, 0, 1, 2, 3]], axis=1).mean())
    seen = float(d.groupby("wy").rh.sum().mean()); frozen_C = rh_ann - seen
    r["RHSOM_annual_gC"] = rh_ann; r["rh_seen_by_N_gC"] = seen; r["frozen_respired_C_gC"] = frozen_C; r["RHSOM_Nov_to_Apr_gC_calendar"] = rhs_nov_apr
    r["illustration_N_if_frozen_C_carried_thawed_NC_gNm2_all_layers_upper_bound"] = frozen_C * r["all_layers"]["NC_gross_over_rh"]; r["illustration_net_if_same_immob_fraction"] = frozen_C * r["all_layers"]["NC_gross_over_rh"] * (1 - r["all_layers"]["gross_plain"] and (1 - d[d.il >= 0].groupby("wy").immob_plain.sum().mean() / r["all_layers"]["gross_plain"]))
    R[k] = r
    print(k, "RHSOM %.1f gC/yr, seen by N %.1f, frozen-season C with no N flux %.1f (%.0f %%); N:C gross/rh L1-5 %.4f all %.4f humic %.4f; illustration: gross N from that C at thawed N:C = %.2f g N m-2 yr-1 (upper bound), net at the thawed-season immob fraction = %.2f" % (rh_ann, seen, frozen_C, 100 * frozen_C / rh_ann, r["L1_5"]["NC_gross_over_rh"], r["all_layers"]["NC_gross_over_rh"], r["humic"]["NC_gross_over_rh"], r["illustration_N_if_frozen_C_carried_thawed_NC_gNm2_all_layers_upper_bound"], r["illustration_net_if_same_immob_fraction"]))
json.dump(R, open(sys.argv[1], "w"), indent=1)
