#!/usr/bin/env python3
"""S109 fig 213: restart layer C:N L1-L7 at y100 by arm + gates table."""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
cn = {"CK start": [86.9, 89.1, 106.3, 310.8, 350.4, 139.2, 40.9], "REF100": [80.8, 82.3, 100.2, 309.8, 344.6, 149.2],
      "G 1.10 t25": [82.1, 83.8, 116.9, 274.8, 288.4, 133.5], "G 1.20 t25": [83.2, 84.9, 127.5, 261.9, 273.6, 127.5],
      "G 1.10 t20": [82.6, 84.4, 117.0, 273.9, 298.0, 134.1], "R t25": [82.7, 84.6, 104.1, 281.0, 306.4, 132.9]}
f, (a, b) = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [1, 1.25]})
for k, v in cn.items(): a.plot(range(1, len(v) + 1), v, "o-", label=k)
a.axhspan(36, 79, color="g", alpha=.12, label="gate 36-79 (L1-L3)"); a.set_yscale("log"); a.set_xlabel("restart layer"); a.set_ylabel("C:N"); a.legend(fontsize=8); a.set_title("Layer C:N at y100 (100 yr from CK copy, T1 r=0.3 + gate 3 + F1-F3)")
rows = [["gate", "G1.10 t25", "G1.20 t25", "G1.10 t20", "R t25"],
        ["L1-L3 in 36-79", "fail", "fail", "fail", "fail"], ["L1-L3 rise <=20%", "pass (+10.0)", "pass (+19.9)", "pass (+10.1)", "pass (-2.1)"],
        ["L1-L3 SOC <5% vs REF100", "pass (-0.16)", "pass (-0.16)", "pass (-0.04)", "pass (-0.14)"], ["col. N (code/unit)", "pass", "pass", "pass", "pass"],
        ["org AVLN 2-24 ug/g", "1.5 low", "1.4 low", "1.4 low", "1.6 low"], ["NPP +-10%", "pass", "pass", "pass", "pass"],
        ["SN/give-up = REF (2)", "pass 2", "pass 2", "fail 3", "pass 2"], ["ALD vs REF 0.718", "-6%", "-4%", "-10%", "-0.3%"]]
b.axis("off"); t = b.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8.5); t.scale(1, 1.6)
b.set_title("Gates (REF100 = binR109 switch-off, same years; REF L1-L3 also fails range, 1.4 ug/g)", fontsize=9)
f.tight_layout(); f.savefig("figs/hg_t2_fig213_s109_guard_respire.png", dpi=110)
