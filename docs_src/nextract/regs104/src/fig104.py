"""§104 fig207: F4 2+1 chain — outputs and energy match; remaining restart difference is growingttime."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path(__file__).parent; D = H / "data"; O = H / "figs"; O.mkdir(exist_ok=True)
G = json.load(open(D / "dataN104_growingttime.json"))
E2 = json.load(open(H.parent / "s102/data/dataN102_chain_energy.json"))
E3 = json.load(open(H.parent / "s103/data/dataN103_chain_energy_F3.json"))
fl = np.array(G["FL"]["growingttimeA"]["data"], float)[:, 0]
bon = np.array(G["Bon"]["growingttimeA"]["data"], float)[:, 0]
fa = np.array(G["FA"]["growingttimeA"]["data"], float)[:, 0]
gt_fl = G["FL"]["growingttime"]["data"][0]
gt_bon = G["Bon"]["growingttime"]["data"][0]
fig, ax = plt.subplots(1, 2, figsize=(12.4, 4.8))
a = ax[0]
idx = np.arange(10)
a.plot(idx, fl, "o-", color="tab:green", lw=2, label="continuous F_L (end of yr 3)")
a.plot(idx, bon, "s--", color="tab:red", lw=1.5, label="2+1 Bon (F4 on, end of yr 3)")
a.plot(idx, fa, "x:", color="tab:gray", lw=1, label="A restart (end of yr 2), source of Bon")
a.axhline(gt_fl, color="tab:green", ls=":", lw=0.7)
a.axhline(gt_bon, color="tab:red", ls=":", lw=0.7)
a.set(xlabel="queue index (0 = front = newest)", ylabel="growingttime (degree-days)",
      title="remaining restart difference: growingttime / growingttimeA", xticks=idx)
a.legend(fontsize=8, loc="upper right")
a.set_ylim(250, 300)
a.text(0.02, 0.02, "Bon growingttime stayed at the yr-2 value (279.1)\nand that stale value was pushed. Continuous set it\nto 255.2 in yr 3 and pushed that. topt/eetmx/LAI match.",
       transform=a.transAxes, fontsize=8, va="bottom", bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
a = ax[1]
labs = ["§101 no fix", "§102 F1+F2", "§103 F3", "§104 F4"]
# summary bars: first day of energy difference; first month of RHSOM / GPP difference
# F3: energy day 167, RHSOM month 0, GPP month 5
# F4: energy none (physics), RHSOM none, GPP none; restart growingttime only
yd = [0, 0, 167, 365]
a.barh(range(4), yd, color=["tab:gray", "tab:purple", "tab:green", "tab:blue"])
a.set_yticks(range(4), labs); a.invert_yaxis()
a.set(xlabel="first day of year 3 whose column enthalpy differs (365 = no difference)",
      title="thermal / snow / RHSOM hand-over")
a.text(5, 3, "energy + all output nc identical\n(incl. January RHSOM, GPP, LAI).\nrestart-eq.nc: only growingttime,\ngrowingttimeA remain.", fontsize=8, va="center")
a.text(5, 2, "energy exact 166 days; RHSOM differs in January", fontsize=8, va="center", color="0.25")
fig.suptitle("§104 F4: 2+1 chain is not bitwise (restart growingttime only). 50+50 was not run.")
fig.tight_layout()
fig.savefig(O / "hg_t2_fig207_s104_restart_chain_F4.png", dpi=110)
