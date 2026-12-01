import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = json.load(open("/home/ejafarov/tem-dev/hg_t2/dataN2/an66.json")); T = d["phi_table"]; ph = [0.2, 0.1, 0.05, 0.02, 0.01]; k = [str(p) for p in ph]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
a = ax[0]; c = [T[x]["NET"] for x in k]; lo = [T[x]["range"]["NET"][0] for x in k]; hi = [T[x]["range"]["NET"][1] for x in k]
a.fill_between(ph, lo, hi, color="C0", alpha=.25, label="first-order range"); a.plot(ph, c, "o-", color="C0", label="central: net min = inorganic uptake")
a.plot(ph, [T[x]["Uinorg"] for x in k], "s--", color="C1", label="inorganic uptake (not at steady state)")
a.axhline(.42, color="r", ls="--", label="target 0.42"); a.axhline(d["supply_bound_Uinorg_max"], color="gray", ls=":", label="supply bound (AVLN→0) %.2f" % d["supply_bound_Uinorg_max"])
a.axhspan(.117, .134, color="k", alpha=.12, label="measured B5-B8 (0.117-0.134)")
a.set_xscale("log"); a.invert_xaxis(); a.set_xticks(ph); a.set_xticklabels([str(p) for p in ph]); a.minorticks_off(); a.set_xlabel("phi_max"); a.set_ylabel("g N m-2 yr-1"); a.set_title("(a) predicted net min vs phi_max"); a.legend(fontsize=7, loc="upper left"); a.set_ylim(0, .5)
b = ax[1]; b.plot(ph, [T[x]["AVLN"] for x in k], "o-", color="C2", label="AVLN (g N m-2)"); b.fill_between(ph, [T[x]["range"]["AVLN"][0] for x in k], [T[x]["range"]["AVLN"][1] for x in k], color="C2", alpha=.2)
b.axhline(.48, color="C2", ls=":", label="AVLN target 0.48")
b.plot(ph, [T[x]["dORGN_dt"] for x in k], "s-", color="C3", label="dORGN/dt (gate |.|<=0.02)"); b.axhline(.02, color="C3", ls=":")
b.set_xscale("log"); b.invert_xaxis(); b.set_xticks(ph); b.set_xticklabels([str(p) for p in ph]); b.minorticks_off(); b.set_xlabel("phi_max"); b.set_title("(b) AVLN and ORGN drift at fnloss 0.0026"); b.legend(fontsize=7)
cc = ax[2]; C = d["cost"]; lab = ["sp200", "sp300"]; cen = [C["sp200"][1], C["sp300"][1]]; rr = [C["rerun_sp200"][1], C["rerun_sp300"][1]]; wc = [C["sp200"][2] + C["rerun_sp200"][2], C["sp300"][2] + C["rerun_sp300"][2]]
x = np.arange(2); cc.bar(x, cen, .5, color="C0", label="5 arms, central"); cc.bar(x, rr, .5, bottom=cen, color="C1", label="one rerun")
cc.scatter(x, wc, marker="v", color="k", zorder=5, label="worst case + rerun")
cc.axhline(.50, xmax=.5, color="r", ls="--"); cc.axhline(.55, xmin=.5, color="r", ls="--"); cc.text(.02, .51, "cap 0.50", color="r", fontsize=8); cc.text(1.0, .56, "cap 0.55", color="r", fontsize=8)
cc.set_xticks(x); cc.set_xticklabels(lab); cc.set_ylabel("core-h"); cc.set_ylim(0, .7); cc.set_title("(c) cost, 5 arms (215 s builds, 50 s sp200 per 100 yr)"); cc.legend(fontsize=7, loc="upper left")
fig.suptitle("§66 PHIPLAN (read-only, 0 core-h): phi_max on the moss-on configuration", fontsize=11); fig.tight_layout(); fig.savefig("/tmp/g66/hg_t2_fig125_phiplan.png", dpi=130)
