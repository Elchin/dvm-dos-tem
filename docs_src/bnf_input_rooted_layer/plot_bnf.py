
import sys, json, numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pathlib import Path
B = Path.home()/'tem-dev/bnf_layer'; HY = Path.home()/'tem-dev/recal_campaign/hybrid_20261213'
OUT = B/'wt/docs/bnf_input_rooted_layer'; OUT.mkdir(parents=True, exist_ok=True)
RUNS = [r for r in sys.argv[1:]] or ['SCI_09_off', 'SCI_09_on', 'GEN_f03', 'GEN_f05', 'GEN_f07', 'GEN_f05_k02', 'SCI_00_on', 'SCI_02_on']
def path(n): return (B/'runs'/n) if (B/'runs'/n).exists() else HY/'runs'/n
def ld(n, v, f='monthly'):
    p = path(n)/'output'/('%s_%s_eq.nc' % (v, f))
    if not p.exists(): return None
    d = nc.Dataset(p); x = np.ma.filled(d[v][:].astype(float), np.nan); dims = d[v].dimensions; d.close()
    # pick the active cell
    if 'y' in dims:
        sl = x.reshape(x.shape[0], -1, x.shape[-2] * x.shape[-1]) if x.ndim >= 3 else x
        flat = x.reshape(x.shape[:-2] + (-1,)); good = np.where(np.isfinite(flat).reshape(-1, flat.shape[-1]).any(0))[0]
        x = flat[..., good[0]]
    return x, dims
def annual(x):   # monthly (time[,...]) -> annual sums over extra dims
    if x.ndim > 1: x = np.nansum(x.reshape(x.shape[0], -1), 1)
    return x.reshape(-1, 12).sum(1)
res = {}
for n in RUNS:
    r = {}
    a = ld(n, 'AVLN'); t = ld(n, 'LAYERTYPE'); g = ld(n, 'GPP'); nm = ld(n, 'NETNMIN')
    if a is None: continue
    A = a[0]
    if A.ndim == 2:   # layered (time, layer)
        r['avln0'] = A[11::12, 0]; r['avlnr'] = np.nansum(A[11::12, 1:], 1); r['prof'] = np.nanmean(A[-120:], 0)
    else:
        r['avlntot'] = A[11::12]
    r['gpp'] = annual(g[0]); r['netnmin'] = annual(nm[0]) if nm is not None else None
    r['type'] = t[0][-1] if t is not None else None
    res[n] = r
fig, ax = plt.subplots(2, 2, figsize=(12, 8)); ax = ax.ravel()
for n, r in res.items():
    yrs = np.arange(len(r['gpp']))
    ax[0].plot(yrs, r['gpp'], label=n, lw=1)
    if 'avln0' in r: ax[1].plot(np.arange(len(r['avln0'])), r['avln0'], label=n, lw=1); ax[2].plot(np.arange(len(r['avlnr'])), r['avlnr'], label=n, lw=1)
    if r['netnmin'] is not None: ax[3].plot(yrs, r['netnmin'], label=n, lw=0.8)
ax[0].set_title('GPP (g C m$^{-2}$ yr$^{-1}$), eq stage'); ax[1].set_title('AVLN layer 0 (moss), December (g N m$^{-2}$)')
ax[2].set_title('AVLN layers $\\geq$1 (rooted + below), December (g N m$^{-2}$)'); ax[3].set_title('NETNMIN (g N m$^{-2}$ yr$^{-1}$)')
ax[2].set_yscale('log'); ax[3].set_ylim(-0.05, 0.15)
for a in ax: a.set_xlabel('eq year'); a.grid(alpha=0.3)
ax[0].legend(fontsize=7, ncol=2); fig.suptitle('CMT06 (S3L6_CMT06_09 parameters unless noted): BNF routing variants'); fig.tight_layout()
fig.savefig(OUT/'fig1_eq_trajectories.png', dpi=110)
fig, ax = plt.subplots(figsize=(9, 4.5)); w = 0.8 / max(1, len(res)); i = 0
for n, r in res.items():
    if 'prof' not in r: continue
    p = r['prof']; k = int(np.sum(np.isfinite(p) & (p != 0))); k = min(max(k, 8), 14)
    ax.bar(np.arange(k) + i * w, np.maximum(p[:k], 1e-6), width=w, label=n); i += 1
ax.set_yscale('log'); ax.set_xlabel('soil layer index (0 = moss)'); ax.set_ylabel('AVLN, mean of last 10 eq years (g N m$^{-2}$)')
ax.legend(fontsize=7, ncol=2); ax.grid(alpha=0.3, axis='y'); ax.set_title('Inorganic N profile at the end of the eq spin'); fig.tight_layout()
fig.savefig(OUT/'fig2_avln_profile.png', dpi=110)
summ = {n: dict(avln0_end=float(r['avln0'][-10:].mean()) if 'avln0' in r else None, avlnr_end=float(r['avlnr'][-10:].mean()) if 'avlnr' in r else None,
                gpp_end=float(r['gpp'][-10:].mean()), prof=[float(v) for v in r['prof'][:12]] if 'prof' in r else None,
                types=[int(v) for v in r['type'][:12]] if r['type'] is not None else None,
                gpp_y=[float(v) for v in r['gpp'][[0, 10, 50, 100, 200, 500, 1000, 1500, -1]]],
                avln0_y=[float(v) for v in r['avln0'][[0, 10, 50, 100, 200, 500, 1000, 1500, -1]]] if 'avln0' in r else None) for n, r in res.items()}
(B/'plot_summary.json').write_text(json.dumps(summ, indent=1)); print(json.dumps(summ, indent=0)[:4000])
