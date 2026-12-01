#!/usr/bin/env python3
"""§79 ALDGAP scoring: sp y21-40 ALD and T(5 cm) JJA/DJF/annual for the 9 runs. usage: an79a2.py OUT.json"""
import sys, json, numpy as np, an78b as m
R = {}
names = ["AB", "AL", "AO", "AL6", "AL6D", "AT2", "AT2C", "AT2K", "AW", "AC", "AS", "AK", "AD"]
for n in names:
    s = "N2_T_R79_" + n; t = m.thermal(s, "sp", 20, 40); a = np.array(t["ald_full"])
    R[n] = dict(ALD=t["ALD"], ALD_med=float(np.median(a[20:40])), ALD_all40=float(np.nanmean(a)), T5_JJA=t["T005_JJA"], T5_DJF=t["T005_DJF"], T5_ann=t["T005_ann"], T50_ann=t["T050_ann"], ALD_y21_40=[float(x) for x in a[20:40]])
b, l = R["AB"], R["AL"]
for n in names:
    R[n]["dALD_vs_AB_cm"] = 100 * (R[n]["ALD"] - b["ALD"]); R[n]["dT5JJA_vs_AB"] = R[n]["T5_JJA"] - b["T5_JJA"]
    R[n]["dALD_vs_AL_cm"] = 100 * (R[n]["ALD"] - l["ALD"]); R[n]["dT5JJA_vs_AL"] = R[n]["T5_JJA"] - l["T5_JJA"]
json.dump(R, open(sys.argv[1], "w"), indent=1)
print("%-4s %7s %7s %8s %8s | vs AB: dALD cm dT5JJA | vs AL: dALD cm dT5JJA" % ("run", "ALD", "ALDmed", "T5JJA", "T5DJF"))
for n in names: r = R[n]; print("%-4s %7.3f %7.3f %8.2f %8.2f |  %+7.1f %+7.2f |  %+7.1f %+7.2f" % (n, r["ALD"], r["ALD_med"], r["T5_JJA"], r["T5_DJF"], r["dALD_vs_AB_cm"], r["dT5JJA_vs_AB"], r["dALD_vs_AL_cm"], r["dT5JJA_vs_AL"]))
