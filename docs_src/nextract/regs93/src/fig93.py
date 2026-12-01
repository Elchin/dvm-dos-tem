#!/usr/bin/env python3
"""§93 fig186: schematics (plan documents, no model run). (a) toy one-layer AVLN budget for the June L2 safety-net event: month-start A0 and the
constant extraction rt = 0.95 A0 are the median values of the 62 June-L2 give-ups of the §92 D1 run (A0 0.0211, rt 0.0200, own mineralisation 0.0165 g N/m2/month);
the first-order sink coefficients are ILLUSTRATIVE. (b) B2 mineral-layer initial N: legacy uniform initsoln vs N = C/cn_min_init (arithmetic from CMT06 initminec 175000,
initsoln 2206, initshlwc+initdeepc+initminec = 185782; WORK_NOTES s70)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
A0, rt, m, tau = 0.0211, 0.0200, 0.0165, 0.2
def run(f, n=20000):
    t = np.linspace(0, 1, n); dt = t[1]; A = np.zeros(n); A[0] = A0
    for i in range(n - 1): A[i + 1] = A[i] + dt * f(A[i], t[i])
    return t, A
cases = {"legacy (CK): own mineralisation replenishes": lambda A, t: m - rt - 0.3 * A,
         "T1+T2 as built: replenishment moved by AVLN-weight, extraction constant": lambda A, t: (-2.0 * A if A > 0 else 0.0) - rt - 0.3 * max(A, 0),
         "option 1: extraction limiter rx = min(rt, A/tau)": lambda A, t: (-2.0 * max(A, 0)) - min(rt, max(A, 0) / tau) - 0.3 * max(A, 0)}
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
for (k, f), c in zip(cases.items(), ["grey", "#d62728", "#2ca02c"]):
    t, A = run(f); ax[0].plot(t, A * 1e3, color=c, label=k)
ax[0].axhline(0, color="k", lw=0.8); ax[0].set_xlabel("month fraction"); ax[0].set_ylabel("layer AVLN (mg N/m2)"); ax[0].legend(fontsize=7, loc="upper right")
ax[0].set_title("(a) toy: why the pool layer crosses zero before month end (ILLUSTRATIVE coefficients;\nA0, rt, mineralisation = median of the 62 June-L2 events). Red < 0 = integrator give-up", fontsize=9)
C = 175000.0; leg = 2206.0 * C / 185782.0; cn = [20, 24.6, 30]; N = [C / x for x in cn]
lab = ["legacy\n(C:N 84.2)"] + [f"C:N {x}" for x in cn]; v = [leg] + N
ax[1].bar(lab, v, color=["grey", "#1f77b4", "#2ca02c", "#ff7f0e"])
for i, x in enumerate(v): ax[1].text(i, x, f"{x:.0f}" + ("" if i == 0 else f"\n(+{x - leg:.0f})"), ha="center", va="bottom", fontsize=8)
ax[1].set_ylabel("mineral-layer ORGN at init (g N/m2)"); ax[1].set_ylim(0, 10500)
ax[1].set_title("(b) B2 v1 start N in the mineral layers (initminec 175000 g C/m2); extra N is one-time\n(CK NINPUT = 0.60 g N/m2/yr: +5036 g = about 8,400 yr of input)", fontsize=9)
fig.tight_layout(); fig.savefig("figs/hg_t2_fig186_s93_plans_schematic.png", dpi=105); print("ok")
