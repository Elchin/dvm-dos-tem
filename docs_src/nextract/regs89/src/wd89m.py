import sys, json, numpy as np, pandas as pd
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2"; D = json.load(open(sys.argv[1])); out = {}
for lab in ("MA", "CS11"):
    r = D[lab]; w = pd.read_csv(S / r["site"] / "output/water_daily.csv", usecols=["day", "qover", "qdrain", "L0_liq", "L0_dz"] ); y0, y1 = r["bageq_years"]
    w["y"] = w.day // 365; w = w[(w.y >= y0) & (w.y <= y1)]; doy = w.day % 365; mon = np.minimum((doy // 30.4167).astype(int), 11) + 1
    w["k"] = w.qover / w.L0_liq.clip(lower=1e-9); w["mon"] = mon; g = w.groupby("mon").agg(qover=("qover", "sum"), k=("k", "sum"), l0=("L0_liq", "mean"))
    ny = y1 - y0 + 1; out[lab] = {int(m): {"qover_mm": float(v.qover / ny), "Ko_month": float(v.k / ny), "L0_liq_mean": float(v.l0)} for m, v in g.iterrows()}
    print(lab, " ".join("%d:%.0f/%.1f/%.2f" % (m, v["qover_mm"], v["Ko_month"], v["L0_liq_mean"]) for m, v in out[lab].items()))
json.dump(out, open(sys.argv[2], "w"), indent=1)
