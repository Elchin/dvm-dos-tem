#!/usr/bin/env python3
"""WORK_NOTES_hg_t2 section 33: deep-permafrost Hg check on the T3K state (and the FC1R f_conn sensitivity).
Reads existing run outputs only (no runs). Writes docs_src/deep_s33/data/deep_s33.json and figures 59-62.
usage: python3 docs_src/deep_s33/src/deep_s33.py   (run from the worktree root)"""
import json, csv, sys
from pathlib import Path
import numpy as np, netCDF4 as nc
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = Path.home() / 'tem-dev/hg_t2'; D0 = Path.home() / 'tem-dev/hg_t0/data'
WT = Path.cwd(); OUT = WT / 'docs_src/deep_s33/data'; FIG = WT / 'docs_src/figures_hg_t2'; OUT.mkdir(parents=True, exist_ok=True)

def rd(d, v):
    for st in ('sc', 'tr'):
        p = d / f'{v}_{st}.nc'
        if p.exists():
            with nc.Dataset(p) as Dd:
                name = v.rsplit('_', 1)[0]; a = Dd[name][:].astype(float); a = np.ma.filled(np.ma.masked_invalid(a), np.nan)
                a = np.where(np.abs(a) > 1e20, np.nan, a); a = np.where(a == -9999.0, np.nan, a)
                t0 = int(Dd['time'][0])
            if a.ndim >= 3: a = a[..., 0, 0]   # pixel (0, 0) as deep_an.py / site_an.py
            return a
    return None

RUNS = {  # tag: (dir, first year)
 'T3K_TVC': (H / 'out/T3K_TVC_Warming_nfeed/main/output', 1950), 'T3K_HPC': (H / 'out/T3K_HPC_Warming_nfeed/main/output', 1950),
 'T3K_TLK': (H / 'sites2/T3K_proxy_tr/output', 1901),
 'FC1R_TVC': (H / 'out/FC1R_TVC_Warming_nfeed/main/output', 1950), 'FC1R_HPC': (H / 'out/FC1R_HPC_Warming_nfeed/main/output', 1950),
 'FC1R_TLK': (H / 'sites2/FC1R_proxy_tr/output', 1901),
 'W6T3K_TVC_ctl': (H / 'out/W6_T3K_TVC_ctl/output', 2025), 'W6T3K_TVC_w8': (H / 'out/W6_T3K_TVC_w8/output', 2025),
 'W6T3K_HPC_ctl': (H / 'out/W6_T3K_HPC_ctl/output', 2025), 'W6T3K_HPC_w8': (H / 'out/W6_T3K_HPC_w8/output', 2025),
}
def ov(top, dz, a, b): return np.clip(np.minimum(top + dz, b) - np.maximum(top, a), 0, None) / np.where(dz > 0, dz, np.nan)

res = {}; RES_ZREF = {}
for tag, (d, y0) in RUNS.items():
    if not d.exists(): print('missing', tag, d); continue
    hs, z, dz = rd(d, 'HGSOIL_monthly'), rd(d, 'LAYERDEPTH_monthly'), rd(d, 'LAYERDZ_monthly')
    soc = sum(np.nan_to_num(rd(d, v + '_yearly')) for v in ('SOMRAWC', 'SOMA', 'SOMPR', 'SOMCR'))
    ald = rd(d, 'ALD_yearly'); ny = hs.shape[0] // 12; dec = np.arange(ny) * 12 + 11
    yrs = y0 + np.arange(ny)
    ts = {}
    zmax_run = float(np.nanmax(ald)) if ald is not None else np.nan
    # Layer geometry shifts by ~0.01 m between years (organic-layer thickness), so fixed-depth cuts move whole layer
    # fractions across the cut. Deep stores are therefore tracked by LAYER INDEX: the set of layers whose top at the
    # last December is >= the cut (mineral layers keep their index and thickness in these runs).
    zref = zmax_run
    if tag.startswith('W6'): zref = RES_ZREF.get(tag.split('_')[1], zmax_run)   # W6: the 2024 permafrost table of the T3K base
    mL = dec[-1]; top = z[mL]
    def iset(c): return np.where(np.isfinite(top) & (top >= c - 1e-6))[0]
    sets = {'gt1': iset(1.0), 'pf': iset(zref)}
    # count the set from the BOTTOM of the valid layers: organic layers split / merge near the surface (HPC), which
    # shifts top-down indices, but the deep mineral layers keep their position counted from the bottom
    nvalid_end = int(np.sum(np.isfinite(top) & (dz[mL] > 0)))
    def bot(m, ii):
        nv = int(np.sum(np.isfinite(z[m]) & (dz[m] > 0))); return np.array(ii) - nvalid_end + nv
    for k, ii in sets.items():
        ts[k] = np.array([np.nansum(np.nan_to_num(hs[m][bot(m, ii)])) for m in dec]) / 1000   # mg/m2
    ts['C_gt1'] = np.array([np.nansum(np.nan_to_num(soc[i][bot(m, sets['gt1'])])) for i, m in enumerate(dec)]) / 1000   # kg C/m2
    ts['C_pf'] = np.array([np.nansum(np.nan_to_num(soc[i][bot(m, sets['pf'])])) for i, m in enumerate(dec)]) / 1000
    for k, (a, b) in {'0_1': (0, 1), '1_3': (1, 3), 'col': (0, 99)}.items():
        ts[k] = np.array([np.nansum(np.nan_to_num(hs[m]) * np.nan_to_num(ov(z[m], dz[m], a, b))) for m in dec]) / 1000
    rmax = np.full(ny, zref); NV = sorted({int(np.sum(np.isfinite(z[m]) & (dz[m] > 0))) for m in dec}); print('  valid-layer counts over run', tag, NV)
    if not tag.startswith('W6'): RES_ZREF[tag.split('_')[1]] = zmax_run if tag.startswith('T3K') else RES_ZREF.get(tag.split('_')[1], zmax_run)
    def slope(y, n=None):
        x = yrs if n is None else yrs[-n:]; yy = y if n is None else y[-n:]
        return float(np.polyfit(x, yy, 1)[0] * 1000)  # ug/m2/yr
    m = dec[-1]; ok = np.isfinite(z[m]) & np.isfinite(dz[m]) & (dz[m] > 0)
    lay = [dict(top=float(z[m][i]), dz=float(dz[m][i]), hg_ug=float(hs[m][i]), soc_g=float(soc[-1][i]),
                hg_per_m=float(hs[m][i] / dz[m][i] / 1000), hgc=float(hs[m][i] / soc[-1][i]) if soc[-1][i] > 1 else None) for i in np.where(ok)[0]]
    fl = {}
    for v in ('HG_DEP_yearly', 'HG_EXPORT_yearly', 'HG_EVASION_yearly', 'HG_UPTAKE_yearly', 'HG_DOWN_yearly', 'HG_MIXDOWN_yearly'):
        a = rd(d, v)
        if a is not None: fl[v.replace('_yearly', '')] = float(np.nanmean(a.reshape(a.shape[0], -1)[:, 0]))
    for v in ('HG_RETAIN_monthly', 'HG_ORGEXP_monthly', 'HG_DRAIN_monthly', 'HG_THAWEV_monthly', 'HG_THAWEX_monthly', 'HG_FOLIAR_monthly', 'HG_SINK0_monthly'):
        a = rd(d, v)
        if a is not None: a = a.reshape(a.shape[0], -1)[:, 0]; fl[v.replace('_monthly', '')] = float(np.nansum(a) / ny)
    C13 = sum(L['soc_g'] * max(0, min(L['top'] + L['dz'], 3) - max(L['top'], 1)) / L['dz'] for L in lay)
    Cpf = sum(L['soc_g'] * max(0, L['top'] + L['dz'] - max(L['top'], rmax[-1])) / L['dz'] for L in lay)
    r = dict(years=[int(yrs[0]), int(yrs[-1])], zmax_run=zmax_run, zmax_end=float(rmax[-1]), ald_last20=float(np.nanmean(ald[-20:])) if ald is not None else None,
             Hg_0_1m_mg=float(ts['0_1'][-1]), Hg_1_3m_mg=float(ts['1_3'][-1]), Hg_gt1m_mg=float(ts['gt1'][-1]), Hg_pf_mg=float(ts['pf'][-1]), Hg_col_mg=float(ts['col'][-1]),
             C_1_3m_kg=C13 / 1000, HgC_1_3m=ts['1_3'][-1] * 1000 / C13 if C13 > 0 else None, C_pf_kg=Cpf / 1000,
             HgC_pf=float(ts['pf'][-1] / ts['C_pf'][-1]) if ts['C_pf'][-1] > 0 else None, zref=float(zref), pf_top=float(top[sets['pf'][0]]) if len(sets['pf']) else None, gt1_top=float(top[sets['gt1'][0]]) if len(sets['gt1']) else None, hg_per_m_1_3=float(ts['1_3'][-1] / 2),
             rate_gt1=slope(ts['gt1']), rate_gt1_last25=slope(ts['gt1'], 25), rate_pf=slope(ts['pf']), rate_col=slope(ts['col']), rate_col_last25=slope(ts['col'], 25),
             rate_0_1=slope(ts['0_1']), dC_gt1_kg=float(ts['C_gt1'][-1] - ts['C_gt1'][0]), d_gt1_mg=float(ts['gt1'][-1] - ts['gt1'][0]),
             flux_mean=fl, layers=lay, ts={k: [round(float(x), 5) for x in v] for k, v in ts.items()}, yrs=[int(x) for x in yrs])
    if ts['C_pf'][-1] > 0: r['dHgC_pf_per_kyr'] = r['rate_pf'] * 1000 / (ts['C_pf'][-1] * 1000)   # ug/m2/yr x 1000 yr / g C/m2
    fc = 0.582 if tag.startswith('T3K') or tag.startswith('W6') else None
    if fc and 'HG_ORGEXP' in fl: r['retain_est'] = fl['HG_ORGEXP'] * (1 - fc) / fc   # organic-layer share only (melt overland retention not output)
    r['retain'] = fl.get('HG_RETAIN', r.get('retain_est'))
    r['share_retain_to_pf'] = r['rate_pf'] / r['retain'] if r.get('retain') else None
    r['share_dep_to_pf'] = r['rate_pf'] / fl['HG_DEP'] if fl.get('HG_DEP') else None
    r['share_col_to_pf'] = r['rate_pf'] / r['rate_col'] if r['rate_col'] > 0 else None
    res[tag] = r
    print(f"{tag:15s} {r['years']} zmax {zmax_run:.2f} Hg0-1 {r['Hg_0_1m_mg']:.1f} Hg1-3 {r['Hg_1_3m_mg']:.1f} >1m {r['Hg_gt1m_mg']:.1f} pf {r['Hg_pf_mg']:.1f} "
          f"HgC1-3 {r['HgC_1_3m']:.3f} HgCpf {r['HgC_pf']:.3f} pftop {r['pf_top']} dHgC/kyr {r.get('dHgC_pf_per_kyr',0):.4f} ret {r.get('retain') or 0:.3f} sh_ret {r['share_retain_to_pf'] or 0:.2f} sh_dep {r['share_dep_to_pf'] or 0:.3f} sh_col {r['share_col_to_pf'] or 0:.2f} | rate>1 {r['rate_gt1']:.2f} (l25 {r['rate_gt1_last25']:.2f}) pf {r['rate_pf']:.2f} col {r['rate_col']:.2f} 0-1 {r['rate_0_1']:.2f} dC>1 {r['dC_gt1_kg']:.2f}")
    print('   flux', {k: round(v, 3) for k, v in fl.items()})

# 5d reference (section 10, deep_an.py on P5F3) for context
ref = json.load(open(H / 'an2/deep_6a.json')).get('P5F3', {})

# ---------------- observations ----------------
def fnum(x):
    try: v = float(x); return v if v > -998 else np.nan
    except Exception: return np.nan
S = list(csv.DictReader(open(D0 / 'schuster_cores.csv', encoding='latin-1')))
kz, kh, kb, kc, kr, ka, kt = 'Depth (cm)', 'STHg  (ng Hg/g soil dry weight)', 'BD (g/cm3)', 'SOC (%)', 'RHgC (mg Hg/g C)', 'Age (YBP)', 'soil Type'
sch = [dict(site=r['Site ID'], z=fnum(r[kz]) / 100, hg=fnum(r[kh]), bd=fnum(r[kb]), soc=fnum(r[kc]), rhgc=fnum(r[kr]), age=fnum(r[ka]), typ=r[kt], thaw=fnum(r['Thaw Depth (cm)']) / 100) for r in S]
for s in sch: s['perm'] = s['hg'] * s['bd']   # ng/g x g/cm3 = mg/m3 = mg/m2 per m depth
def q(a, p=(25, 50, 75)): a = np.array([x for x in a if np.isfinite(x)]); return [float(np.percentile(a, x)) for x in p] + [int(a.size)]
deep = [s for s in sch if s['z'] >= 1.0]
obs = dict(schuster_all=dict(STHg=q([s['hg'] for s in sch]), RHgC=q([s['rhgc'] for s in sch]), n=len(sch)),
           schuster_ge1m=dict(STHg=q([s['hg'] for s in deep]), RHgC=q([s['rhgc'] for s in deep]), BD=q([s['bd'] for s in deep]), Hg_per_m=q([s['perm'] for s in deep])),
           schuster_1_3m=dict(Hg_per_m=q([s['perm'] for s in deep if s['z'] < 3]), RHgC=q([s['rhgc'] for s in deep if s['z'] < 3])),
           schuster_TL_ge1m=dict(STHg=q([s['hg'] for s in deep if s['site'] == 'TL']), RHgC=q([s['rhgc'] for s in deep if s['site'] == 'TL']), Hg_per_m=q([s['perm'] for s in deep if s['site'] == 'TL'])))
# dated-interval accumulation (consecutive 14C-dated samples in a core; stock by trapezoid of STHg x BD over depth)
acc = []
for site in sorted({s['site'] for s in sch}):
    c = sorted([s for s in sch if s['site'] == site and np.isfinite(s['z']) and np.isfinite(s['perm'])], key=lambda s: s['z'])
    dated = [s for s in c if np.isfinite(s['age']) and s['age'] > 0]
    for a, b in zip(dated[:-1], dated[1:]):
        if b['age'] <= a['age']: continue
        pts = [s for s in c if a['z'] <= s['z'] <= b['z']]
        zz = np.array([s['z'] for s in pts]); pp = np.array([s['perm'] for s in pts])
        st = float(np.trapz(pp, zz)) if len(pts) > 1 else np.nan
        acc.append(dict(site=site, z0=a['z'], z1=b['z'], age0=a['age'], age1=b['age'], stock_mg=st, rate_ug=st / (b['age'] - a['age']) * 1000))
obs['schuster_dated_acc'] = acc
A = list(csv.DictReader(open(next((D0 / 'azaroff').rglob('*.csv')), encoding='latin-1')))
az = [dict(z=fnum(r['D_ave']) / 100, soc=fnum(r['SOC']), hg=fnum(r['STHg']), rhgc=fnum(r['RHgC'])) for r in A]
azm = [a for a in az if a['z'] >= 1 and np.isfinite(a['soc']) and a['soc'] < 20]
obs['azaroff_min_ge1m'] = dict(RHgC=q([a['rhgc'] for a in azm], (25, 50, 75, 90, 95, 99)), STHg=q([a['hg'] for a in azm]))
# Toolik active-layer pits (file hg_t0/data/obrist_toolik_soildata_mercury.xlsx; the Olson et al. 2018 Toolik pits)
import openpyxl
ws = openpyxl.load_workbook(D0 / 'obrist_toolik_soildata_mercury.xlsx', read_only=True, data_only=True).worksheets[0]
tlk = []
for r in ws.iter_rows(values_only=True, min_row=2):
    if r[0] is None or r[9] is None or r[10] is None or not isinstance(r[3], int): continue
    try: a, b = str(r[6]).split(' to '); z0 = float(a) / 100; z1 = float(b) / 100 if b.strip() != '?' else z0 + 0.1
    except Exception: continue
    tlk.append(dict(pit=r[3], hor=r[7], z=(z0 + z1) / 2, hg=float(r[9]), soc=float(r[10]), hgc=float(r[9]) / (float(r[10]) * 10)))
obs['toolik_pits'] = dict(n=len(tlk), HgC_B=q([t['hgc'] for t in tlk if t['hor'] == 'B']), HgC_O=q([t['hgc'] for t in tlk if t['hor'] == 'O']), Hg_B=q([t['hg'] for t in tlk if t['hor'] == 'B']))
print(json.dumps({k: v for k, v in obs.items() if k != 'schuster_dated_acc'}, indent=0))
for a in acc: print('acc', a['site'], round(a['z0'], 2), round(a['z1'], 2), a['age0'], a['age1'], round(a['stock_mg'], 2), round(a['rate_ug'], 2))
json.dump(dict(model=res, obs=obs), open(OUT / 'deep_s33.json', 'w'), indent=1, default=float)

# ---------------- figures ----------------
col = {'TVC': 'tab:blue', 'HPC': 'tab:orange', 'TLK': 'tab:green'}
def prof(L, key):
    zz, vv = [], []
    for l in L:
        v = l.get(key)
        if v is None: continue
        zz += [l['top'], l['top'] + l['dz']]; vv += [v, v]
    return np.array(zz), np.array(vv)
# fig59: Hg:C profile
fig, ax = plt.subplots(1, 2, figsize=(11, 6), sharey=True)
for s in sch:
    if np.isfinite(s['rhgc']) and s['z'] > 0: ax[0].plot(s['rhgc'], s['z'], '.', color='0.6' if s['typ'].lower().startswith('peat') or s['soc'] > 20 else 'k', ms=3, alpha=.5)
a50 = obs['azaroff_min_ge1m']['RHgC']; ax[0].axvspan(a50[0], a50[2], ymin=0, ymax=1, color='y', alpha=.15, label='Azaroff 2026 mineral >=1 m IQR')
ax[0].axvline(a50[5], color='y', ls=':', label='Azaroff p99')
for t in tlk: ax[0].plot(t['hgc'], t['z'], 'x', color='tab:green', ms=4, alpha=.6)
for tag, r in res.items():
    if tag.startswith('W6'): continue
    site = tag.split('_')[1]; zz, vv = prof(r['layers'], 'hgc')
    ax[0].plot(vv, zz, color=col[site], ls='-' if tag.startswith('T3K') else '--', label=tag)
for site in ('TVC', 'HPC'):
    if site in ref: zz, vv = prof(ref[site]['layers'], 'hgc'); ax[0].plot(vv, zz, color=col[site], ls=':', lw=1, label=f'5d P5F3 {site} (sec. 10)')
ax[0].set_xlim(0, 8); ax[0].set_xlabel('Hg:C (ug Hg / g C)'); ax[0].set_ylabel('depth (m)'); ax[0].invert_yaxis(); ax[0].set_ylim(5, 0)
ax[0].plot([], [], 'k.', label='Schuster 2018 cores (mineral)'); ax[0].plot([], [], '.', color='0.6', label='Schuster cores (peat / SOC>20%)'); ax[0].plot([], [], 'x', color='tab:green', label='Toolik pits (Olson 2018 data)')
ax[0].legend(fontsize=6.5, loc='lower right'); ax[0].set_title('a) Hg:C by depth, model end of run vs observed')
for s in sch:
    if np.isfinite(s['perm']) and s['z'] > 0: ax[1].plot(s['perm'], s['z'], '.', color='k', ms=3, alpha=.4)
for tag, r in res.items():
    if tag.startswith('W6'): continue
    site = tag.split('_')[1]; zz, vv = prof(r['layers'], 'hg_per_m')
    ax[1].plot(vv, zz, color=col[site], ls='-' if tag.startswith('T3K') else '--', label=tag)
ax[1].set_xscale('log'); ax[1].set_xlim(1, 500); ax[1].set_xlabel('Hg per m depth (mg/m2 per m) = STHg x BD'); ax[1].set_title('b) Hg stock density')
ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIG / 'hg_t2_fig59_s33_deep_profiles.png', dpi=110); plt.close(fig)
# fig60: deep store time series
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for tag, r in res.items():
    site = tag.split('_')[1]
    if tag.startswith('T3K') or tag.startswith('FC1R'):
        ax[0].plot(r['yrs'], np.array(r['ts']['pf']) - r['ts']['pf'][0], color=col[site], ls='-' if tag.startswith('T3K') else '--', label=f"{tag} ({r['rate_pf']:.2f} ug/m2/yr)")
    elif tag.startswith('W6'):
        base = res.get(f'T3K_{site}')
        off = (base['ts']['pf'][-1] - base['ts']['pf'][0]) if base else 0
        ax[0].plot(r['yrs'], np.array(r['ts']['pf']) - r['ts']['pf'][0] + off, color=col[site], ls=':' if tag.endswith('ctl') else '-.', lw=1, label=f"{tag} ({r['rate_pf']:.2f})")
ax[0].set_ylabel('change in Hg below the 1950-2024 max thaw (mg/m2)'); ax[0].set_title('a) permafrost Hg store (layers below max ALD); W6 = T3K 2025-99 ctl / +8 C', fontsize=9); ax[0].legend(fontsize=6.5)
rates = [a['rate_ug'] for a in acc if np.isfinite(a['rate_ug'])]; labs = [f"{a['site']} {a['z0']:.1f}-{a['z1']:.1f}m" for a in acc if np.isfinite(a['rate_ug'])]
ax[1].barh(range(len(rates)), rates, color='0.5', label='Schuster 2018 dated intervals')
mm = [(t, res[t]['rate_pf']) for t in ('T3K_TVC', 'T3K_HPC', 'T3K_TLK', 'FC1R_TVC', 'FC1R_HPC') if t in res]
for i, (t, v) in enumerate(mm): ax[1].barh(len(rates) + i, v, color=col[t.split('_')[1]], hatch='' if t.startswith('T3K') else '//')
ax[1].set_yticks(range(len(rates) + len(mm))); ax[1].set_yticklabels(labs + [f'model {t}' for t, _ in mm], fontsize=7); ax[1].set_xlabel('ug Hg/m2/yr (cores: dated interval; model: permafrost store)')
ax[1].set_title('b) model rate vs 14C-dated core intervals')
fig.tight_layout(); fig.savefig(FIG / 'hg_t2_fig60_s33_deep_rate.png', dpi=110); plt.close(fig)
# fig61: where the soil Hg input goes (per-year means of the run), T3K and FC1R
fig, ax = plt.subplots(figsize=(10, 4.2)); tags = [t for t in ('T3K_TVC', 'FC1R_TVC', 'T3K_HPC', 'FC1R_HPC', 'T3K_TLK', 'FC1R_TLK') if t in res]
items = [('deposition to soil (HG_DEP)', lambda r: r['flux_mean'].get('HG_DEP', np.nan)), ('column accumulation', lambda r: r['rate_col']),
         ('flow-path retention', lambda r: r.get('retain') or np.nan), ('permafrost-store accumulation', lambda r: r['rate_pf']), ('THg export', lambda r: r['flux_mean'].get('HG_EXPORT', np.nan))]
w = 0.16
for j, (lab, f) in enumerate(items): ax.bar(np.arange(len(tags)) + (j - 2) * w, [f(res[t]) for t in tags], w, label=lab)
ax.axhspan(0.79, 9.31, color='0.85', zorder=0, label='Schuster 2018 dated-core accumulation range 0.79-9.31')
ax.set_xticks(range(len(tags))); ax.set_xticklabels(tags); ax.set_ylabel('ug Hg/m2/yr (run mean)'); ax.legend(fontsize=7, ncol=2)
ax.set_title('Soil Hg input vs accumulation and permafrost uptake (TVC/HPC 1950-2024, Toolik proxy 1901-1975)', fontsize=9)
fig.tight_layout(); fig.savefig(FIG / 'hg_t2_fig61_s33_deep_budget.png', dpi=110); plt.close(fig)
print('figs written')
