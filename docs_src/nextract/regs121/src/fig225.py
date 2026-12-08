import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path.home(); R = json.load(open(H / "tem-dev/hg_t2/regr121/rec121.json"))
rows = []
nm = {"Toolik CMT06 CK (X3 lineage, RI test base)": "Toolik CMT06 CK (Toolik cell)", "Toolik CMT05 T5_K (\u00a7116)": "Toolik CMT05 T5_K (Toolik cell)", "Betty Pingo W4x (stageE, later)": "stageE W4x (CMT01, 64.70N 148.32W)"}
for r in R["records"]:
    for c in r.get("cells", []):
        lab = nm.get(r["label"], r["label"]) + ("" if len(r["cells"]) == 1 else " cell %s" % (tuple(c["yx"]),))
        dc = r.get("deep_carbon"); dc = 1 if dc == 1 else 0
        rows.append((lab, c["bulk"], [x for x in c["L1_3"] if x], dc, c.get("cmt")))
rows.append(("Gydan CMT70 rmf1, median of 49 restarts", float(np.median(R["gydan_rmf1_bulk"])), [], 1, 70))
fig, ax = plt.subplots(figsize=(12.5, 8)); y = np.arange(len(rows))[::-1]
for yy, (lab, b, L, dc, cmt) in zip(y, rows):
    ax.barh(yy, b, color="tab:green" if dc else "0.7", height=0.6)
    for l in L: ax.plot(l, yy, "k|", ms=9)
ax.axvline(55, color="tab:red", ls="--"); ax.text(56, y[0] + 0.6, "org_reinit target 55", color="tab:red", fontsize=8)
ax.axvline(25, color="tab:blue", ls=":"); ax.text(26, y[-1] - 0.9, "d2m mode-2 target 25", color="tab:blue", fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(["%s [CMT%s]" % (r[0], r[4]) for r in rows], fontsize=7.5); ax.set_xscale("log"); ax.set_xlim(8, 20000)
ax.set_xlabel("organic C:N (bulk of TYPEsoil 1-2 layers = bar; L1-L3 = ticks), existing restarts, log scale")
ax.set_title("§121  Where could RI act? green = deep_carbon 1 in the record config, grey = off (key absent -> default 0)\nRI needs deep_carbon 1 (+ d2m_transfer_gate 1|3 in the arm) for d2m; org re-init needs organic-layer C:N > 55 (any deep_carbon)", fontsize=9)
plt.tight_layout(); plt.savefig(H / "tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig225_ri_where_can_act.png", dpi=130); print("ok", len(rows))
