#!/usr/bin/env python3
"""TOOLIK_C scoring (read-only on outputs). The J_T / J_snow formula is copied from the Calibration-expert kit v4.6
obs_score_s1.score_case (read-only copy in src/toolik_c/kitcopy, md5s in MD5_at_copy.txt), with one adaptation: the Hg
Toolik tr stage is 75 yr (1901-1975; n <= 75 rule), so the 1999-2011 sensor-months are paired with model years
shifted by SHIFT (default 36 -> 1963-1975). J_T_est = J_T_shift(case) - J_T_shift(control) + 1.229 (R0_X3_fl03 kit value). Snow survey dates
(2014-2016) are shifted by 41 yr (-> 1973-1975) for J_snow (report only).
usage: tcscore.py OUTDIR [shift] [cell_y cell_x]"""
import json, sys, datetime as dt
from pathlib import Path
import numpy as np, netCDF4 as nc
KC = Path.home() / 'tem-dev/hg_t2/src/toolik_c/kitcopy'; OBS = json.load(open(KC / 'toolik_obs.json')); FY = 1901
def rd(d, v, f, cell=(0, 0)):
    p = Path(d) / f'{v}_{f}_tr.nc'
    if not p.exists(): return None
    ds = nc.Dataset(p); a = np.array(ds.variables[v][:], float); dims = ds.variables[v].dimensions; ds.close()
    a = np.where(np.abs(a) > 1e30, np.nan, a); a = a[..., cell[0], cell[1]]
    if 'pft' in dims or ('pftpart' in dims): a = np.nansum(a.reshape(a.shape[0], -1), 1) if a.ndim > 1 else a
    return a
def jt(d, shift=36, cell=(0, 0), sshift=41):
    sc = OBS['scoring']; T = rd(d, 'TLAYER', 'monthly', cell); Z = rd(d, 'LAYERDZ', 'monthly', cell)
    S = rd(d, 'SNOWTHICK', 'daily', cell)
    Zc = np.where(np.isfinite(Z) & (Z > 0) & (Z < 100), Z, 0.0); mid = np.cumsum(Zc, 1) - Zc / 2
    def mT(y, m, z):
        i = (y - shift - FY) * 12 + m - 1
        if i < 0 or i >= T.shape[0]: return np.nan
        ok = (Zc[i] > 0) & np.isfinite(T[i])
        return float(np.interp(z, mid[i][ok], T[i][ok], left=np.nan, right=np.nan)) if ok.sum() > 1 else np.nan
    P = [(it['month'], mT(it['year'], it['month'], it['depth_m']), it['T_C']) for it in OBS['soil_T_series']]
    P = [p for p in P if np.isfinite(p[1])]; mo = np.array([p[0] for p in P]); e = np.array([p[1] - p[2] for p in P])
    sT = sc['sigma_T_C']; bD = e[np.isin(mo, [12, 1, 2])].mean(); bJ = e[np.isin(mo, [6, 7, 8])].mean(); rm = np.sqrt((e ** 2).mean())
    JT = float(np.mean([(bD / sT) ** 2, (bJ / sT) ** 2, (rm / sT) ** 2]))
    JS = None
    if S is not None:
        def si(date):
            t = dt.date.fromisoformat(date); return (t.year - sshift - FY) * 365 + min(t.timetuple().tm_yday, 365) - 1
        sp = [(float(S[si(x['date'])]), x['snow_depth_m']) for x in OBS['snow_dated'] if 0 <= si(x['date']) < len(S)]
        ds_ = np.array([m - o for m, o in sp if np.isfinite(m)]); JS = float(np.mean((ds_ / sc['sigma_snow_m']) ** 2)) if len(ds_) else None
    return {'J_T': round(JT, 4), 'J_snow': None if JS is None else round(JS, 4), 'T_DJF_bias': round(float(bD), 2), 'T_JJA_bias': round(float(bJ), 2),
            'T_RMSE': round(float(rm), 2), 'n_T': int(len(e)), 'shift': shift, 'snow_shift': sshift, 'n_snow': 0 if S is None else int(len(ds_))}
def ann(d, v, f, cell=(0, 0), how='sum'):
    a = rd(d, v, f, cell)
    if a is None: return None
    if f == 'monthly':
        a = a[: a.size // 12 * 12].reshape(-1, 12); a = a.sum(1) if how == 'sum' else (a[:, -1] if how == 'dec' else a.mean(1))
    return a
def cstats(d, cell=(0, 0), win=(1946, 1975)):
    i0, i1 = win[0] - FY, win[1] - FY + 1; o = {}
    for v, f, h in [('GPP', 'monthly', 'sum'), ('NPP', 'monthly', 'sum'), ('NPP', 'yearly', 'sum'), ('RHSOM', 'monthly', 'sum'), ('RECO', 'monthly', 'sum'),
                    ('SHLWC', 'yearly', 'm'), ('DEEPC', 'yearly', 'm'), ('MINEC', 'yearly', 'm'), ('SOC', 'monthly', 'dec'), ('VEGC', 'yearly', 'm'),
                    ('AVLN', 'yearly', 'm'), ('LAI', 'yearly', 'm'), ('NINPUT', 'yearly', 'm'), ('NLOST', 'yearly', 'm'), ('ALD', 'yearly', 'm'),
                    ('HG_DOCEXP', 'monthly', 'sum'), ('INGPP', 'monthly', 'sum')]:
        if v in o: continue
        a = ann(d, v, f, cell, h)
        if a is not None and len(a) >= i1: o[v] = round(float(np.nanmean(a[i0:i1])), 3)
    g = ann(d, 'GPP', 'monthly', cell); o['GPP_1901_10'] = round(float(np.nanmean(g[:10])), 2)
    o['GPP_last10'] = round(float(np.nanmean(g[-10:])), 2)
    l = ann(d, 'LAI', 'yearly', cell)
    if l is not None: o['LAI_1901_10'] = round(float(np.nanmean(l[:10])), 3)
    n = ann(d, 'NEE', 'monthly', cell)
    if 'RECO' in o and 'GPP' in o: o['NEE'] = round(o['RECO'] - o['GPP'], 2)
    return o
if __name__ == '__main__':
    d = sys.argv[1]; sh = int(sys.argv[2]) if len(sys.argv) > 2 else 36
    cell = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 0)
    print(json.dumps({'thermal': jt(d, sh, cell), 'C': cstats(d, cell)}, indent=1))
