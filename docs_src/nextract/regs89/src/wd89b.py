#!/usr/bin/env python3
"""§89 item 1 (existing output): drain vs overland leaching channels from water_daily.csv.
Model (Soil_Bgc deltan): lost = fnloss*( dzAVLN/totdzliq*qdrain + AVLN0/liq0*qover ); overland term drains layer 0 ONLY.
Daily coefficients: kd = qdrain/sum(liq L0..L7), ko = qover/L0_liq. Annual K = sum over days. Prediction with the window-mean AVLN."""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; D = json.load(open(sys.argv[1])); out = {}
FN = {"MA": 0.01, "A0C": 0.01, "K": 0.01, "CS11": 7.63e-05, "CS12": 0.0004739, "CS21": 0.000231}
FN.update({k: v for k, v in (a.split("=") for a in sys.argv[3:])} if len(sys.argv) > 3 else {})
for lab, r in D.items():
    if lab not in FN: continue
    w = pd.read_csv(S / r["site"] / "output/water_daily.csv", usecols=lambda c: c in ("day", "year", "qover", "qdrain", "L0_liq") or (c.startswith("L") and c.endswith("_liq")))
    y0, y1 = r["bageq_years"]; w["year"] = w["day"] // 365; w = w[(w.year >= y0) & (w.year <= y1)]; ny = y1 - y0 + 1
    liqc = [f"L{i}_liq" for i in range(8)]; tot = w[liqc].sum(axis=1).clip(lower=1e-9); l0 = w.L0_liq.clip(lower=1e-9)
    Ko = float((w.qover / l0).sum() / ny); Kd = float((w.qdrain / tot).sum() / ny)
    A0 = r["layers"][0]["AVLN"]; Ac = sum(l["AVLN"] for l in r["layers"]); fn = float(FN[lab])
    po, pdn = fn * Ko * A0, fn * Kd * Ac; book = r["DIN_leach"]
    out[lab] = {"qover_mm_yr": float(w.qover.sum() / ny), "qdrain_mm_yr": float(w.qdrain.sum() / ny), "L0_liq_mean_mm": float(w.L0_liq.mean()), "Ko_yr": Ko, "Kd_yr": Kd, "fnloss": fn, "pred_over": po, "pred_drain": pdn, "pred_total": po + pdn, "booked_DIN": book, "over_share_pred": po / (po + pdn) if po + pdn > 0 else None}
    print(lab, "qover %.0f qdrain %.0f mm/yr  Ko %.2f/yr Kd %.2f/yr  fnloss %.2e | pred over %.4f drain %.4f total %.4f vs booked DIN %.4f (ratio %.2f) over-share %.2f" % (out[lab]["qover_mm_yr"], out[lab]["qdrain_mm_yr"], Ko, Kd, fn, po, pdn, po + pdn, book, (po + pdn) / book if book else float('nan'), out[lab]["over_share_pred"] or 0))
json.dump(out, open(sys.argv[2], "w"), indent=1)
