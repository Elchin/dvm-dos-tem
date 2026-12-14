#!/usr/bin/env python3
"""Figures for docs/tipmip_rock_temperature_output.md from the tipmip test runs on calib-elchin.
usage: plot_trock.py RUNS_DIR OUTDIR   (RUNS_DIR = ~/tem-dev/tipmip_runs/runs)"""
import sys, numpy as np, netCDF4 as nc, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
runs, outd = sys.argv[1], sys.argv[2]; y, x = 0, 0
def rd(run, f, v):
    return np.ma.filled(nc.Dataset(f'{runs}/{run}/output/{f}')[v][:, :, y, x].astype(float), np.nan)
R = 'new_broad_rock'
TL = rd(R, 'TLAYER_monthly_tr.nc', 'TLAYER'); LZ = rd(R, 'LAYERDEPTH_monthly_tr.nc', 'LAYERDEPTH'); LDZ = rd(R, 'LAYERDZ_monthly_tr.nc', 'LAYERDZ')
TR = rd(R, 'TROCK_monthly_tr.nc', 'TROCK'); RZ = rd(R, 'ROCKDEPTH_monthly_tr.nc', 'ROCKDEPTH'); RDZ = rd(R, 'ROCKDZ_monthly_tr.nc', 'ROCKDZ')
ns = int(np.sum(~np.isnan(LDZ[-1])))
T = np.concatenate([TL[:, :ns], TR], 1)                                   # (900, ns+5) soil + rock
top = np.concatenate([LZ[-1, :ns], RZ[-1]]); dz = np.concatenate([LDZ[-1, :ns], RDZ[-1]])
edges = np.append(top, top[-1] + dz[-1]); mid = top + dz / 2
yrs = 1901 + np.arange(900) / 12.0
# fig 1: depth-time heatmap, soil + rock, last 10 years monthly and 75-yr annual means
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1.3, 1]))
s = slice(-120, None); te = np.append(yrs[s], yrs[s][-1] + 1 / 12)
v = np.nanmax(np.abs(T[s] - np.nanmean(T[s])))
m = ax[0].pcolormesh(te, edges, T[s].T, cmap='RdBu_r', vmin=np.nanmean(T[s]) - v, vmax=np.nanmean(T[s]) + v, shading='flat')
ann = T.reshape(75, 12, -1).mean(1); ye = 1901 + np.arange(76)
m2 = ax[1].pcolormesh(ye, edges, ann.T, cmap='viridis', shading='flat')
for a, t in ((ax[0], 'monthly TLAYER + TROCK, 1966-1975'), (ax[1], 'annual mean, 1901-1975')):
    a.set_yscale('symlog', linthresh=1.0); a.invert_yaxis(); a.axhline(edges[ns], color='k', lw=0.8, ls='--')
    a.set_ylabel('depth below soil surface (m)'); a.set_title(t, fontsize=10); a.set_ylim(edges[-1], 0)
ax[0].text(te[2], edges[ns] * 1.15, 'top of rock', fontsize=8)
plt.colorbar(m, ax=ax[0], label='degree_C'); plt.colorbar(m2, ax=ax[1], label='degree_C')
fig.suptitle(f'dvmdostem tipmip test, Toolik demo pixel (0,0): {ns} soil layers to {edges[ns]:.2f} m + 5 rock layers to {edges[-1]:.1f} m', fontsize=10)
fig.tight_layout(); fig.savefig(f'{outd}/trock_fig1_depth_time.png', dpi=100); plt.close(fig)
# fig 2: trumpet curve and amplitude vs depth
c = T[s].reshape(10, 12, -1)
fig, ax = plt.subplots(1, 2, figsize=(10, 4.6))
ax[0].plot(c.mean((0, 1)), mid, 'k-o', ms=3, label='annual mean')
ax[0].plot(c.mean(0).min(0), mid, 'b-', label='coldest month (mean)'); ax[0].plot(c.mean(0).max(0), mid, 'r-', label='warmest month (mean)')
for mo, col in ((0, 'C0'), (6, 'C3')):
    ax[0].plot(c[:, mo].mean(0), mid, '--', color=col, lw=0.8, label=['Jan', '', '', '', '', '', 'Jul'][mo])
ax[0].set_yscale('symlog', linthresh=1.0); ax[0].invert_yaxis(); ax[0].axhline(edges[ns], color='k', lw=0.6, ls=':')
ax[0].set_xlabel('temperature (degree_C)'); ax[0].set_ylabel('layer mid-depth (m)'); ax[0].legend(fontsize=8); ax[0].set_title('1966-1975 climatology, soil (TLAYER) + rock (TROCK)', fontsize=9)
amp = (c.max(1) - c.min(1)).mean(0)
ax[1].semilogx(amp[:ns], mid[:ns], 'o-', color='C2', label='soil layers (TLAYER)'); ax[1].semilogx(amp[ns:], mid[ns:], 's-', color='C1', label='rock layers (TROCK)')
ax[1].set_yscale('symlog', linthresh=1.0); ax[1].invert_yaxis(); ax[1].set_xlabel('mean annual range of monthly T (K)'); ax[1].legend(fontsize=8)
ax[1].set_title('seasonal amplitude damps with depth', fontsize=9)
fig.tight_layout(); fig.savefig(f'{outd}/trock_fig2_profile_amplitude.png', dpi=100); plt.close(fig)
# fig 3: last 3 years, bottom soil layer + rock layers, monthly means and daily TROCK; restart TSrock
D = rd('new_rock_daily', 'TROCK_daily_tr.nc', 'TROCK'); TS = nc.Dataset(f'{runs}/new_rock_daily/output/restart-tr.nc')['TSrock'][y, x]
fig, ax = plt.subplots(figsize=(10, 4.4))
dy = 1973 + np.arange(3 * 365) / 365.0; my = yrs[-36:] + 1 / 24
ax.plot(my, TL[-36:, ns - 1], 'k-', lw=1.5, label=f'bottom soil layer {ns - 1} (TLAYER monthly)')
for k in range(5):
    ax.plot(dy, D[-3 * 365:, k], color=f'C{k}', lw=0.6, alpha=0.6)
    ax.plot(my, TR[-36:, k], 'o-', color=f'C{k}', ms=3, lw=1, label=f'rock {k}: {RZ[-1, k]:.1f}-{RZ[-1, k] + RDZ[-1, k]:.1f} m (TROCK monthly; thin = daily)')
    ax.plot(1976, TS[k], 'x', color=f'C{k}', ms=9, mew=2)
ax.plot([], [], 'kx', label='restart-tr.nc TSrock (= last daily TROCK)')
ax.set_xlabel('year'); ax.set_ylabel('degree_C'); ax.legend(fontsize=7, ncol=2, loc='lower left'); ax.set_title('Rock temperatures 1973-1975 at the Toolik demo pixel', fontsize=10)
fig.tight_layout(); fig.savefig(f'{outd}/trock_fig3_timeseries_restart.png', dpi=100); plt.close(fig)
print('wrote 3 figures to', outd)
