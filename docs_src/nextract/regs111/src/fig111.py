#!/usr/bin/env python3
"""S111 fig 215: RI L1-L3 C:N trajectory (S110 RI25/50/100 + S111 RI200) vs REF200, and gates table (y101-200 vs REF200, binR110)."""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
f, (a, c) = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [.8, 1.3]})
yr = [0, 25, 50, 100, 200]
for i, (l, v) in enumerate({"L1": [55, 58.2, 60.1, 63.7, 65.3], "L2": [55, 58.9, 60.8, 64.7, 66.4], "L3": [55, 56.7, 58.3, 62.3, 66.8], "bulk L1-L3": [55, 57.3, 59.0, 62.9, 66.5]}.items()):
    a.plot(yr, v, "o-", label=l, lw=2.5 if l.startswith("bulk") else 1)
a.axhline(66, color="orange", ls="--", label="+20% of 55"); a.axhline(79, color="r", ls="--", label="79"); a.axhline(87.6, color="k", ls=":", label="REF200 bulk y200")
a.set_xlabel("year after re-init"); a.set_ylabel("C:N"); a.legend(fontsize=8); a.set_title("RI (R t25 + re-init 55): L1-L3 C:N")
rows = [["gate (y101-200 vs REF200)", "RI200", "result"], ["G1 N closure", "closed", "pass"], ["G2 DIN <= 1.02 ref", "0.4339 vs 0.4287 (+1.2%)", "pass"],
        ["G2 DON drop <= 10%", "0.0558 vs 0.0415", "pass"], ["G3 NPP / GPP +-10%", "+4.3% / +3.4%", "pass"], ["G4 / G5", "no flag / band no worse", "pass"],
        ["(a) dU", "+16.6%", "improved"], ["(b) CN_org", "0.715", "improved"], ["(c) org_ugg", "1.54", "improved"],
        ["L1-L3 in 36-79 (y200)", "65.3/66.4/66.8", "pass"], ["L1-L3 rise <=20% from 55", "+18.7/+20.7/+21.5 (bulk +20.9)", "FAIL (marginal)"],
        ["org AVLN 2-24 ug/g", "an102 1.63 / layers 2.02", "low/edge (ref 1.06/1.96)"], ["ALD / SN-giveup", "+1.4% / 0 events, 2 lines (=ref)", "pass"],
        ["L4-L6 C:N; SOC", "191/197/102 (ref 305/337/156); -3.1%", "report"], ["Rh; N drift", "+6.3%; 0.44 vs 0.57 %/100 yr", "report"]]
c.axis("off"); t = c.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8); t.scale(1, 1.4)
c.set_title("Locked carry rule: CARRIED (3/3 improve, G1-G5 pass); expert rise gate fails marginally by y200", fontsize=9)
f.tight_layout(); f.savefig("figs/hg_t2_fig215_s111_ri200.png", dpi=100)
