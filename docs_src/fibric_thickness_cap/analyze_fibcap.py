#!/usr/bin/env python3
"""analyze_fibcap.py: fibric_max_thick (fibric-thickness-cap) CMT06 control runs, eq stage.

Reads FINISHED run outputs only. Runs: 'off' = wave 3 control S3L3_CMT06_00 (pin 3b4d2bba, no cap)
and cap0p3 / cap0p5 / cap1p0 (3b4d2bba + fibric-thickness-cap, fibric_max_thick 0.3/0.5/1.0 m),
all with the S3L3_CMT06_00 config/parameters (force-cmt 6, -p 100 -e 2000).
Writes results_fibcap.json and fig1..fig3 into OUTDIR.

C budget per year:  d(SOC + VEGC + DEADC + DWDC) - (GPP - RECO - DOCLEACH)            [gC/m2/yr]
N budget per year:  d(VEGNTOT + ORGN + AVLN + DEADN + DWDN) - (NINPUT - NLOST - NLOSTBR - DONLEACH) [gN/m2/yr]
(December-to-December stock changes against the sum of the 12 monthly fluxes; recal-fix run, so
DOC/DON leaching and the below-root N exit are exports.)
"""
import json, os, sys
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

H = os.path.expanduser("~/tem-dev/fibcap")
RUNS = {"off": os.path.expanduser("~/tem-dev/recal_campaign/hybrid_20261213/runs/S3L3_CMT06_00/output"),
        "cap 1.0 m": H + "/cap_runs/cap1p0/output", "cap 0.5 m": H + "/cap_runs/cap0p5/output",
        "cap 0.3 m": H + "/cap_runs/cap0p3/output"}
TGT = {"SHLWC": 3358., "DEEPC": 8401., "MINEC": 44252., "ORGN": 2698.}
OUT = sys.argv[1] if len(sys.argv) > 1 else H + "/analysis"
os.makedirs(OUT, exist_ok=True)
with nc.Dataset(H + "/cmt06_case/run-mask.nc") as m:
    YI, XI = [int(a[0]) for a in np.nonzero(m.variables["run"][:])]

def rd(d, v, f):
    with nc.Dataset("%s/%s_%s_eq.nc" % (d, v, f)) as x:
        a = np.ma.filled(x.variables[v][..., YI, XI].astype("f8"), np.nan)
    while a.ndim > 1 and v not in ("LAYERDZ", "LAYERTYPE", "SOMA", "SOMPR", "SOMCR", "TLAYER"):
        a = np.nansum(a, axis=1)
    return a

def dec(a): return a[11::12]
def ysum(a): return a.reshape(-1, 12).sum(axis=1)

res = {}
for name, d in RUNS.items():
    # finished runs only (never open the output of a running member)
    rl = os.path.join(os.path.dirname(d), "run.log")
    if not (os.path.exists(rl) and "EXIT_CODE=0" in open(rl).read()):
        print("not finished, skipped:", name); continue
    r = {}
    for v in ("SHLWC", "DEEPC", "MINEC", "SHLWDZ"):
        r[v] = rd(d, v, "yearly")
    r["ORGN"] = dec(rd(d, "ORGN", "monthly"))
    lt = dec(rd(d, "LAYERTYPE", "monthly")); dz = dec(rd(d, "LAYERDZ", "monthly"))
    r["FIBDZ"] = np.where(lt == 1, dz, 0).sum(axis=1); r["HUMDZ"] = np.where(lt == 2, dz, 0).sum(axis=1)
    soc = rd(d, "SOC", "monthly"); vegc = rd(d, "VEGC", "monthly"); deadc = rd(d, "DEADC", "monthly"); dwdc = rd(d, "DWDC", "monthly")
    gpp = rd(d, "GPP", "monthly"); reco = rd(d, "RECO", "monthly"); docl = rd(d, "DOCLEACH", "monthly")
    S = dec(soc + vegc + deadc + dwdc)
    r["C_res"] = np.diff(S) - ysum(gpp - reco - docl)[1:]
    vn = rd(d, "VEGNTOT", "monthly"); on = rd(d, "ORGN", "monthly"); an = rd(d, "AVLN", "monthly")
    dn = rd(d, "DEADN", "monthly"); wn = rd(d, "DWDN", "monthly")
    nin = rd(d, "NINPUT", "monthly"); nl = rd(d, "NLOST", "monthly"); nbr = rd(d, "NLOSTBR", "monthly"); dnl = rd(d, "DONLEACH", "monthly")
    SN = dec(vn + on + an + dn + wn)
    r["N_res"] = np.diff(SN) - ysum(nin - nl - nbr - dnl)[1:]
    r["SOC_C"] = dec(soc)
    res[name] = r

summ = {}
for name, r in res.items():
    n = len(r["SHLWC"]); last = n - 1
    tr = lambda a: 100.0 * (np.mean(a[-10:]) - np.mean(a[-110:-100])) / np.mean(a[-110:-100])
    s = {"years": n, "SHLWDZ_m": float(r["SHLWDZ"][last]), "FIBDZ_m": float(r["FIBDZ"][last]), "HUMDZ_m": float(r["HUMDZ"][last]),
         "max_FIBDZ_m": float(np.nanmax(r["FIBDZ"]))}
    for v in TGT:
        s[v] = float(r[v][last]); s[v + "_pct_tgt"] = 100.0 * (r[v][last] - TGT[v]) / TGT[v]
    s["SHLWC_trend_pct_per_century"] = float(tr(r["SHLWC"])); s["DEEPC_trend_pct_per_century"] = float(tr(r["DEEPC"]))
    s["MINEC_trend_pct_per_century"] = float(tr(r["MINEC"]))
    s["SOC_total"] = float(r["SHLWC"][last] + r["DEEPC"][last] + r["MINEC"][last])
    for b in ("C_res", "N_res"):
        a = r[b][10:]   # skip the first 10 eq years (spin-in from the pre-run state)
        s[b + "_max_abs"] = float(np.nanmax(np.abs(a))); s[b + "_mean"] = float(np.nanmean(a))
        s[b + "_max_abs_all"] = float(np.nanmax(np.abs(r[b])))
    summ[name] = s
json.dump({"cell": [YI, XI], "targets": TGT, "summary": summ}, open(OUT + "/results_fibcap.json", "w"), indent=1)

hdr = "%-10s %7s %7s %7s | %9s %9s %9s %8s | %8s %8s | %10s %10s" % ("run", "SHLWDZ", "fibdz", "humdz", "SHLWC%", "DEEPC%", "MINEC%", "ORGN%", "trS%/c", "trD%/c", "Cres_max", "Nres_max")
print(hdr)
for name, s in summ.items():
    print("%-10s %7.3f %7.3f %7.3f | %+8.0f%% %+8.0f%% %+8.0f%% %+7.0f%% | %+8.2f %+8.2f | %10.2e %10.2e" % (
        name, s["SHLWDZ_m"], s["FIBDZ_m"], s["HUMDZ_m"], s["SHLWC_pct_tgt"], s["DEEPC_pct_tgt"], s["MINEC_pct_tgt"], s["ORGN_pct_tgt"],
        s["SHLWC_trend_pct_per_century"], s["DEEPC_trend_pct_per_century"], s["C_res_max_abs"], s["N_res_max_abs"]))

col = {"off": "k", "cap 1.0 m": "tab:blue", "cap 0.5 m": "tab:orange", "cap 0.3 m": "tab:red"}
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
for (v, a) in zip(("SHLWDZ", "SHLWC", "DEEPC", "MINEC"), ax.flat):
    for name, r in res.items():
        a.plot(np.arange(len(r[v])), r[v], color=col[name], lw=1.2, label=name)
    if v in TGT:
        a.axhspan(0.75 * TGT[v], 1.25 * TGT[v], color="g", alpha=0.12, label="target ±25%"); a.axhline(TGT[v], color="g", lw=0.8)
    a.set_title(v + (" (m)" if v == "SHLWDZ" else " (gC/m²)")); a.grid(alpha=0.3)
    if v == "SHLWDZ": a.set_yscale("log")
for a in ax[1]: a.set_xlabel("eq year")
ax[0, 0].legend(fontsize=8)
fig.suptitle("CMT06 wave 3 control (S3L3_CMT06_00), eq stage: fibric_max_thick off vs 1.0 / 0.5 / 0.3 m")
fig.tight_layout(); fig.savefig(OUT + "/fig1_trajectories.png", dpi=110); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for name, r in res.items():
    ax[0].plot(np.arange(1, len(r["C_res"]) + 1), r["C_res"], color=col[name], lw=0.8, label=name)
    ax[1].plot(np.arange(1, len(r["N_res"]) + 1), r["N_res"], color=col[name], lw=0.8, label=name)
ax[0].set_title("C budget residual (gC/m²/yr)"); ax[1].set_title("N budget residual (gN/m²/yr)")
for a in ax: a.set_xlabel("eq year"); a.grid(alpha=0.3)
ax[0].legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT + "/fig2_budget_residuals.png", dpi=110); plt.close(fig)

fig, ax = plt.subplots(1, len(res), figsize=(3.2 * len(res), 4.5), sharey=True)
for a, (name, r) in zip(np.atleast_1d(ax), res.items()):
    d = RUNS[name]
    lt = dec(rd(d, "LAYERTYPE", "monthly"))[-1]; dz = dec(rd(d, "LAYERDZ", "monthly"))[-1]
    c = (rd(d, "SOMA", "yearly")[-1] + rd(d, "SOMPR", "yearly")[-1] + rd(d, "SOMCR", "yearly")[-1])
    k = np.where((lt >= 1) & (lt <= 3) & np.isfinite(dz))[0]
    z = np.concatenate([[0], np.cumsum(dz[k])])
    for i, j in enumerate(k):
        a.barh(0.5 * (z[i] + z[i + 1]), c[j] / max(dz[j], 1e-6) / 1000., height=dz[j] * 0.95,
               color={1: "tab:brown", 2: "tab:olive", 3: "tab:gray"}[int(lt[j])])
    a.set_ylim(min(z[-1], 6.0), 0); a.set_title(name); a.set_xlabel("SOM C density (kgC/m³)"); a.set_xscale("log")
np.atleast_1d(ax)[0].set_ylabel("depth (m): brown fibric, olive humic, grey mineral")
fig.tight_layout(); fig.savefig(OUT + "/fig3_profile_last_eq_year.png", dpi=110); plt.close(fig)
print("wrote", OUT)
