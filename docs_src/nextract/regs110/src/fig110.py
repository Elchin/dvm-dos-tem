#!/usr/bin/env python3
"""S110 fig 214: layer C:N L1-L6 at y100 by arm; re-init L1-L3 bulk C:N trajectory; gates table vs REF100."""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
cn = {"REF100": [80.8, 82.3, 100.2, 309.8, 344.6, 149.2], "G1.20 t25": [83.2, 84.9, 127.5, 261.9, 273.6, 127.5], "R t25": [82.7, 84.6, 104.1, 281.0, 306.4, 132.9],
      "R t20": [84.6, 86.5, 104.2, 277.4, 298.5, 131.5], "RI (R t25 + re-init 55)": [63.7, 64.7, 62.3, 219.7, 232.5, 114.1]}
f, (a, b, c) = plt.subplots(1, 3, figsize=(17, 5.2), gridspec_kw={"width_ratios": [1, .7, 1.5]})
for k, v in cn.items(): a.plot(range(1, 7), v, "o-", label=k)
a.axhspan(36, 79, color="g", alpha=.12, label="36-79"); a.set_yscale("log"); a.set_xlabel("restart layer"); a.set_ylabel("C:N y100"); a.legend(fontsize=8); a.set_title("Layer C:N at y100")
b.plot([0, 25, 50, 100], [55, 57.3, 59.0, 62.9], "o-", label="RI bulk L1-L3"); b.axhline(79, color="r", ls="--", label="79"); b.axhline(96.8, color="k", ls=":", label="R t25 (no re-init)")
b.set_xlabel("year"); b.set_ylabel("C:N"); b.legend(fontsize=8); b.set_title("Re-init relaxation (e-fold ~450-500 yr)")
rows = [["gate (vs REF100)", "G1.10t25", "G1.20t25", "G1.10t20", "Rt25", "Rt20", "RI"],
        ["L1-L3 in 36-79", "base", "base", "base", "base", "base", "pass"], ["rise <=20%", "+10.0", "+19.9", "+10.1", "-2.1", "-2.0", "+17.6*"],
        ["SOC L1-L3 <5%", "-0.16", "-0.16", "-0.04", "-0.14", "-0.15", "+0.46"], ["AVLN 2-24 ug/g", "base 1.5", "base 1.4", "base 1.4", "base 1.6", "base 1.5", "3.0 pass"],
        ["NPP +-10%", "-1.8", "-2.8", "-1.1", "-2.6", "-3.0", "+7.4"], ["SN/give-up (2)", "2", "2", "3 fail", "2", "2", "2"],
        ["ALD (0.718)", "-6%", "-4%", "-10%", "-0.4%", "-12%", "-1%"], ["(a) dU %", "-1.7", "-2.5", "-1.0", "-2.4", "-2.8", "+5.6"],
        ["(b) CN_org", "1.11", "1.17", "1.11", "1.03", "1.04", "0.67"], ["(c) org_ugg", "1.11", "1.05", "1.05", "1.18", "1.12", "2.23"]]
c.axis("off"); t = c.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8); t.scale(1, 1.45)
c.set_title("base = baseline failure (REF100 fails too); * RI rise vs 55 after reset (max layer)", fontsize=9)
f.tight_layout(); f.savefig("figs/hg_t2_fig214_s110_reinit_respire.png", dpi=100)
