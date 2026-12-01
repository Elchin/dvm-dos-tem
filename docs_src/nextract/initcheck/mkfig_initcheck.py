"""Figure for the INITCHECK side note: uniform start soil C:N by CMT, before 99cb5928 vs now.
Data from scripts/util/check_init_soil_cn.py --ref-rev 99cb5928^ --csv (data/start_cn_vs_99cb5928parent.csv)."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = pd.read_csv("data/start_cn_vs_99cb5928parent.csv")
d["ref_start_cn"] = pd.to_numeric(d["ref_start_cn"], errors="coerce")
fig, ax = plt.subplots(figsize=(15, 5.2))
x = np.arange(len(d)); w = 0.4
ax.bar(x - w/2, d.ref_start_cn, w, color="#9ecae1", label="before 99cb5928 (99cb5928^)")
cols = ["#d62728" if f.startswith("HIGH") and "allowed" not in f else "#3182bd" for f in d.flag.fillna("")]
ax.bar(x + w/2, d.start_cn, w, color=cols, label="now (feat/hg-nextract cad760e7); red = flagged > 40")
ax.axhspan(8, 40, color="g", alpha=.07, label="plausible uniform start range 8-40 (checker default)")
ax.axhline(40, color="g", ls="--", lw=.8)
for i, r in d.iterrows():
    if isinstance(r.flag, str) and r.flag.startswith("HIGH"):
        ax.text(i + w/2, r.start_cn + 1, "%.0f" % r.start_cn, ha="center", fontsize=7)
ax.set_xticks(x); ax.set_xticklabels(["%02d" % c for c in d.cmt], fontsize=8)
ax.set_xlabel("CMT (blank light bar = CMT not in the file before 99cb5928)")
ax.set_ylabel("start C:N = (initshlwc+initdeepc+initminec)/initsoln")
ax.set_title("Uniform initial soil C:N by CMT (cmt_bgcsoil.txt): 99cb5928 raised initminec in 06/31/55/61 without rescaling initsoln (CMT00 bare ground is legacy)")
ax.legend(fontsize=8, loc="upper right"); fig.tight_layout()
fig.savefig("../../figures_hg_t2/hg_t2_fig_initcheck_start_cn.png", dpi=130)
