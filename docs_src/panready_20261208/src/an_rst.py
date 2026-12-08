#!/usr/bin/env python3
"""Item 4 restart split tests (sp stage, Toolik CMT06 config, thermal_solver 1, reading-A params, binPR1):
continuous sp75 vs a+b legs (30+45, 60+15) with F4/F5 off and on. Bitwise compare of every *_sp.nc variable over the
overlapping years and of the final restart-sp.nc. Also switch-off identity binPR0 vs binPR1 (continuous, F4/F5 keys 0)."""
import json, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = Path.home() / "tem-dev/panarctic_ready"; R = P / "runs"; OUT = Path(sys.argv[1])
def arr(f, k): return np.ma.filled(nc.Dataset(f)[k][:].astype(float), np.nan)
def same(a, b): return a.shape == b.shape and np.array_equal(a, b, equal_nan=True)
def cmp_outputs(cont, leg, off):
    res = {}
    for f in sorted((R / leg / "output").glob("*_sp.nc")):
        k = f.name.split("_yearly")[0].split("_monthly")[0]; fq = "monthly" if "_monthly_" in f.name else "yearly"; o = off * (12 if fq == "monthly" else 1)
        a = arr(R / cont / "output" / f.name, k)[o:]; b = arr(f, k)
        n = min(len(a), len(b)); d = np.nanmax(np.abs(a[:n] - b[:n])) if n else np.nan
        res[f.name] = dict(identical=bool(same(a[:n], b[:n])), maxabs=float(d) if np.isfinite(d) else 0.0)
    return res
def cmp_restart(a, b):
    A = nc.Dataset(R / a / "output/restart-sp.nc"); B = nc.Dataset(R / b / "output/restart-sp.nc"); out = {}
    for k in A.variables:
        x = np.ma.filled(A[k][:].astype(float), np.nan); y = np.ma.filled(B[k][:].astype(float), np.nan); out[k] = bool(same(x, y))
    return out
S = {}
for f in (0, 1):
    for a in (30, 60):
        o = cmp_outputs(f"RSP_F{f}_C75", f"RSP_F{f}_S{a}b", a); r = cmp_restart(f"RSP_F{f}_C75", f"RSP_F{f}_S{a}b")
        S[f"F{f}_{a}+{75-a}"] = dict(outputs_compared=len(o), outputs_differing=sorted(k for k, x in o.items() if not x["identical"]),
                                    restart_vars=len(r), restart_differing=sorted(k for k, x in r.items() if not x), maxabs={k: x["maxabs"] for k, x in o.items() if not x["identical"]})
o = cmp_outputs("RSP_PR0_C75", "RSP_F0_C75", 0); r = cmp_restart("RSP_PR0_C75", "RSP_F0_C75")
S["switchoff_binPR0_vs_binPR1_C75"] = dict(outputs_compared=len(o), outputs_differing=[k for k, x in o.items() if not x["identical"]], restart_differing=[k for k, x in r.items() if not x])
o = cmp_outputs("RSP_F0_C75", "RSP_F1_C75", 0); r = cmp_restart("RSP_F0_C75", "RSP_F1_C75")
S["F0_vs_F1_continuous_from_restart"] = dict(outputs_compared=len(o), outputs_differing=sorted(k for k, x in o.items() if not x["identical"]), restart_differing=sorted(k for k, x in r.items() if not x))
(OUT / "data").mkdir(parents=True, exist_ok=True); json.dump(S, open(OUT / "data/restart_tests.json", "w"), indent=1)
for k, x in S.items():
    print(k, "outputs %d compared, %d differ;" % (x["outputs_compared"], len(x["outputs_differing"])), "restart differ:", len(x["restart_differing"]), x["restart_differing"][:12], x["outputs_differing"][:8])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for j, var in enumerate(("TLAYER_monthly_sp.nc", "GPP_yearly_sp.nc")):
    k = var.split("_yearly")[0].split("_monthly")[0]; fq = 12 if "monthly" in var else 1
    c0 = arr(R / "RSP_F0_C75/output" / var, k); c1 = arr(R / "RSP_F1_C75/output" / var, k)
    for f, c, col in ((0, c0, "#c33"), (1, c1, "#36c")):
        for a, ls in ((30, "-"), (60, "--")):
            b = arr(R / f"RSP_F{f}_S{a}b/output" / var, k); n = len(b)
            d = (b - c[a * fq:a * fq + n]); d = d.reshape(n, -1)[:, 0, ...] if d.ndim > 1 else d
            d = np.nanmax(np.abs(d.reshape(n, -1)), axis=1)
            ax[j].semilogy(np.arange(a * fq, a * fq + n) / fq, np.maximum(d, 1e-17), ls, color=col, label=f"F4/F5={f}, split {a}+{75-a}")
    ax[j].set_title(f"|leg 2 - continuous| max over layers/cells: {k}"); ax[j].set_xlabel("sp year"); ax[j].axhline(1e-17, color="k", lw=0.5)
ax[0].legend(fontsize=8); fig.suptitle("PANREADY fig 4: sp restart splits vs continuous sp75 (1e-17 floor = bit-identical)"); fig.tight_layout()
fig.savefig(OUT / "figures/panready_fig4_restart_splits.png", dpi=105)
