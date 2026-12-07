#!/usr/bin/env python3
"""S112 fig 216: RI L1-L3 C:N trajectory to yr 300 + gates table y201-300 vs REF300."""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
f, (a, c) = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [.8, 1.3]})
yr = [0, 25, 50, 100, 200, 300]
for l, v in {"L1": [55, 58.2, 60.1, 63.7, 65.3, 67.2], "L2": [55, 58.9, 60.8, 64.7, 66.4, 68.2], "L3": [55, 56.7, 58.3, 62.3, 66.8, 69.9], "bulk L1-L3": [55, 57.3, 59.0, 62.9, 66.5, 69.2]}.items():
    a.plot(yr, v, "o-", label=l, lw=2.5 if l.startswith("bulk") else 1)
a.axhline(66, color="orange", ls="--", label="+20% of 55"); a.axhline(79, color="r", ls="--", label="79"); a.plot([200, 300], [87.6, 84.8], "k:", marker="s", label="REF bulk")
a.set_xlabel("year"); a.set_ylabel("C:N"); a.legend(fontsize=8); a.set_title("RI L1-L3 C:N to yr 300")
rows = [["gate (y201-300 vs REF300)", "RI300", "result"], ["G1 closure", "res max 4.8e-5", "pass"], ["G2 DIN <= 1.02 ref", "0.4324 vs 0.4301 (+0.5%)", "pass"],
        ["G2 DON drop <= 10%", "0.0560 vs 0.0431", "pass"], ["G3 NPP / GPP", "+3.3% / +2.5%", "pass"], ["G4 / G5", "no flag / band, mineral, above-ALD", "pass"],
        ["(a) dU (output NUPTAKE)", "+2.4%", "neutral"], ["(b) CN_org", "0.789", "improved"], ["(c) org_ugg", "1.37", "improved"],
        ["L1-L3 in 36-79", "67.2/68.2/69.9", "pass"], ["L1-L3 rise <=20% from 55", "+22/+24/+27 (bulk +25.8)", "FAIL"],
        ["org AVLN 2-24 ug/g", "an102 1.55 / layers 2.55", "baseline (ref 1.14/2.03)"], ["ALD; SN/give-up", "-0.6%; 0 events, 2 lines (=ref)", "pass"],
        ["L4-L6 C:N; SOC", "178/180/94 (ref 296/327/159); -4.5%", "report"], ["Rh; N drift", "+5.5%; 0.45 vs 0.53 %/100 yr", "report"]]
c.axis("off"); t = c.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(8); t.scale(1, 1.4)
c.set_title("Locked carry rule y201-300: CARRIED (b, c improve; a neutral; G1-G5 pass); expert rise gate fails", fontsize=9)
f.tight_layout(); f.savefig("figs/hg_t2_fig216_s112_ri300.png", dpi=100)
