"""§105 fig208: F5 restart_growingttime — 2+1 chain is bitwise; growingttime end of yr 3 and the rtdpgdd seed."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
H = Path(__file__).parent; D = H / "data"; O = H / "figs"; O.mkdir(exist_ok=True)
G4 = json.load(open(H.parent / "s104/data/dataN104_growingttime.json"))
G5 = json.load(open(D / "dataN105_2p1.json"))["growingttime"]
fl = np.array(G4["FL"]["growingttimeA"]["data"], float)[:, 0]
bon = np.array(G4["Bon"]["growingttimeA"]["data"], float)[:, 0]
g = {k: G5[k]["growingttime"][0] for k in G5}
fig, ax = plt.subplots(1, 2, figsize=(12.4, 4.8))
a = ax[0]
labs = ["A restart\nend yr 2\n(§103 F_A)", "continuous\nF_L yr 3", "§104 Bon\nF4 on", "§105 ID0\nF5 off", "§105 Bon5\nF5 on"]
keys = ["N2_T_R103_F_A", "N2_T_R102_F_L", "N2_T_R104_F_Bon", "N2_T_R105_F_ID0", "N2_T_R105_F_Bon5"]
cols = ["tab:gray", "tab:green", "tab:red", "tab:orange", "tab:blue"]
v = [g[k] for k in keys]
b = a.bar(range(5), v, color=cols)
for i, x in enumerate(v): a.text(i, x + 0.6, "%.4f" % x, ha="center", fontsize=8)
a.set(xticks=range(5), ylim=(240, 290), ylabel="growingttime in restart-eq.nc (degree-days)", title="growingttime written at the end of the leg (7 PFTs, all equal)")
a.set_xticklabels(labs, fontsize=8)
a.text(0.02, 0.97, "F5 off: stale 279.1 (= §104, bit-identical)\nF5 on: 255.2174 = continuous; every output nc,\nenergy_daily physics and restart-eq.nc identical to F_L yr 3",
       transform=a.transAxes, fontsize=8, va="top", bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
a = ax[1]
idx = np.arange(10)
a.plot(idx, fl, "o-", color="tab:green", lw=2.5, label="continuous F_L = §105 Bon5 (F5 on; restart identical)")
a.plot(idx, bon, "s--", color="tab:red", lw=1.3, label="§104 Bon = §105 ID0 (F5 off)")
a.set(xlabel="growingttimeA queue index (0 = newest)", ylabel="degree-days", xticks=idx, ylim=(225, 300),
      title="cause: restart seeds rtdpgdd = growingttime[0] (279.1)")
a.legend(fontsize=8, loc="upper right")
a.text(0.02, 0.02, "Soil_Env restart: d_soid.rtdpgdd = growingttime[0]. Continuous: rtdpgdd = 0 after grow end.\n"
       "Phenology month 0: growingttime = rtdpgdd, then running max -> 279.1 stays.\n"
       "F5 (restart_growingttime=1): rtfrozendays = 110 >= 5 at load -> rtdpgdd = 0 (edall, ed[ip]).",
       transform=a.transAxes, fontsize=7.5, va="bottom", bbox=dict(facecolor="white", edgecolor="none", alpha=0.9))
fig.suptitle("§105 F5: 2+1 restart chain (A 2 yr F1–F3 from CK → B 1 yr F1–F5) is bitwise vs continuous year 3", fontsize=11)
fig.tight_layout(); p = O / "hg_t2_fig208_s105_growingttime_F5.png"
assert not p.exists(); fig.savefig(p, dpi=130); print(p)
