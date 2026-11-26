#!/usr/bin/env python3
"""NLOSS figures: fig61 N total drift + NPP over sp 200 from the copied b4f1 eq state (Hg-branch Hg-off binNL1/binT3 and production
29f26b5d binP29/binP29NL): no extra loss, fnloss 0.3, DON; fig62 change in soil organic N by layer (restart-sp - restart-eq)."""
import json, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T2 = Path.home() / 'tem-dev/hg_t2'; D = T2 / 'dataNL'; F = Path(sys.argv[1])
A = {}; [A.update(json.load(open(D / f))) for f in ('an_B.json', 'an_P.json')]
def sm(a, w=20): a = np.asarray(a, float); return np.convolve(a, np.ones(w) / w, mode='valid')
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
S = [('Hg branch (binNL1, Hg off)', [('NL_H01_S', 'fnloss 0.01, no DON', 'k'), ('NL_H30_S', 'fnloss 0.3', 'tab:orange'), ('NL_D015_S', 'fnloss 0.01 + DON sol 0.015', 'tab:cyan'), ('NL_D025_S', 'fnloss 0.01 + DON sol 0.025', 'tab:blue')]),
     ('Production 29f26b5d (binP29 / binP29NL)', [('NL_P01_S', 'fnloss 0.01, no DON', 'k'), ('NL_P30_S', 'fnloss 0.3', 'tab:orange'), ('NL_PD010_S', 'fnloss 0.01 + DON sol 0.010', 'tab:cyan'), ('NL_PD025_S', 'fnloss 0.01 + DON sol 0.025', 'tab:blue')])]
for j, (tt, runs) in enumerate(S):
    for k, lab, c in runs:
        o = A[k]; N = np.array(o['Ntot_series']); n0 = o['N_restart_eq']
        ax[0, j].plot((N - n0) / n0 * 100, c=c, label=f"{lab} (drift {o['drift_restart_pct_cent']:+.2f} %/100 yr)")
        ax[1, j].plot(np.arange(19, N.size), sm(o['NPP_series']), c=c, label=f"{lab} (last 20 yr {o['NPP_last20']:.1f})")
    ax[0, j].axhline(0, c='grey', lw=0.5); ax[0, j].set_title(tt, fontsize=10)
    for y in (-1, 1): ax[0, j].plot([0, 200], [0, y], ls=':', c='grey', lw=0.8)
    ax[0, j].set_ylabel('total N change since eq (%)\n(dotted: +-0.5 %/100 yr gate)'); ax[1, j].set_ylabel('NPP, 20-yr mean (g C m-2 yr-1)')
    ax[1, j].set_xlabel('year of sp continuation (bnf_asym 0.6, BNF 0.6 g N m-2 yr-1)'); ax[0, j].legend(fontsize=7); ax[1, j].legend(fontsize=7)
fig.suptitle('NLOSS: Toolik CMT06 copy, sp 200 from a copy of the TC_b4f1_A eq state. Drift falls with extra loss, NPP falls with it (DON more than fnloss)', fontsize=10)
fig.tight_layout(); fig.savefig(F / 'hg_t2_fig61_nloss_drift_npp.png', dpi=110)
def g(p, v):
    r = nc.Dataset(p); r.set_auto_mask(False); x = r.variables[v]; a = np.array(x[:], float)
    return np.moveaxis(a, [x.dimensions.index('Y'), x.dimensions.index('X')], [0, 1])[0, 0]
e = g(T2 / 'sites2/NL_H01_S/restart_in/restart-eq.nc', 'orgn'); dz = g(T2 / 'sites2/NL_H01_S/restart_in/restart-eq.nc', 'DZsoil')
m = e > -9000; z = np.cumsum(dz[m]) - dz[m] / 2
fig, ax = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
for j, (tt, runs) in enumerate(S):
    for k, lab, c in runs:
        s = g(T2 / f'sites2/{k}/output/restart-sp.nc', 'orgn'); mm = m & (s > -9000); n = mm.sum()
        zb = np.cumsum(dz[mm]); ax[j].step(np.concatenate([[0], np.cumsum((s - e)[mm])]), np.concatenate([[0], zb]), where='post', c=c, label=f"{lab} (sum {np.sum((s - e)[mm]):+.1f} g N m-2)")
    ax[j].axvline(0, c='grey', lw=0.5); ax[j].set_title(tt, fontsize=10); ax[j].set_xlabel('cumulative change in soil organic N, surface to depth (g N m-2, sp 200)')
    ax[j].legend(fontsize=7)
ax[0].set_ylabel('depth (m)'); ax[0].invert_yaxis()
fig.suptitle('NLOSS: where the surplus N goes. Hg branch (deep_carbon 1): topsoil loses N, gain below ~0.25 m (most below 0.7 m); production: gain in the top 0.2 m', fontsize=10)
fig.tight_layout(); fig.savefig(F / 'hg_t2_fig62_nloss_orgn_layers.png', dpi=110); print('ok')
