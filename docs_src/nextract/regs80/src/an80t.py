#!/usr/bin/env python3
"""§80 item 4 TOL rescoring (read-only, existing output only) with the definitions fixed in dataN80/tol80_defs.md (written before this script was run). usage: an80t.py OUT.json
N per year: tol_N = max(1e-3, 4*ulp32(Mmax ORGN)); layer gate: L1 no regime shift (modal count first 20 vs last 20 yr of the last 100 eq yr), L2 no drift (|slope*100|/mean <= 0.5 % for soil C and soil N)."""
import sys, json, math, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
SITES = {"F1_A": ("N2_T_R78_FA", 1000, 200), "F1_B": ("N2_T_R78_FB", 1000, 200), "INITA_A": ("N2_T_R79_IA", 1000, 200), "INITA_B": ("N2_T_R79_IB", 1000, 200), "B6_A": ("N2_T_R79_BA", 700, 0), "B6_B": ("N2_T_R79_BB", 700, 0)}
def ulp32(x): return 2.0 ** (math.floor(math.log2(x)) - 23)
def ncl(site, st):
    Np = sum(m.ysum(site, v, st) for v in ("VEGNTOT", "ORGN", "AVLN", "DEADN", "DWDN")); f = m.ysum(site, "NINPUT", st) - m.ysum(site, "NLOST", st)
    r = ((Np[1:] - Np[:-1]) - f[1:])[:-1]; M = float(np.nanmax(m.ysum(site, "ORGN", st))); u = ulp32(M); tol = max(1e-3, 4 * u); mx = float(np.nanmax(np.abs(r)))
    return dict(years=len(Np), max_abs=mx, orgn_max=M, ulp32=u, tol_new=tol, ratio_to_ulp=mx / u, old_verdict="pass" if mx <= 1e-3 else "FAIL", new_verdict="pass" if mx <= tol else "FAIL")
def lay(site, st="eq", win=100):
    lt = m.rd(site, "LAYERTYPE", "yearly", st); dz = m.rd(site, "LAYERDZ", "yearly", st); cnt = np.sum(np.isfinite(dz) & (dz > 0), axis=1)
    sig = [tuple(np.nan_to_num(lt[i], nan=-9).astype(int)) for i in range(len(lt))]
    C = sum(m.ysum(site, v, st) for v in ("MINEC", "SHLWC", "DEEPC")); N = m.ysum(site, "ORGN", st) + m.ysum(site, "AVLN", st)
    a = slice(len(cnt) - win, len(cnt)); c = cnt[a]; t = np.arange(win)
    mode = lambda x: int(np.bincount(x).argmax()); sw = int(sum(1 for i in range(len(sig) - win, len(sig)) if sig[i] != sig[i - 1] or cnt[i] != cnt[i - 1]))
    def drift(x): x = x[a]; s = np.polyfit(t, x, 1)[0]; return float(100 * abs(s * 100) / np.mean(x))
    L1 = mode(c[:20]) == mode(c[-20:]); dC, dN = drift(C), drift(N); L2 = dC <= 0.5 and dN <= 0.5
    maj = mode(c); mino = c != maj
    hys = None
    if mino.any(): hys = dict(C_pct=float(100 * (C[a][mino].mean() - C[a][~mino].mean()) / C[a].mean()), N_pct=float(100 * (N[a][mino].mean() - N[a][~mino].mean()) / N[a].mean()), minority_years=int(mino.sum()))
    return dict(old_switches_last100=sw, old_verdict="pass" if sw == 0 else "FAIL", counts_in_window=sorted(set(int(x) for x in c)), mode_first20=mode(c[:20]), mode_last20=mode(c[-20:]), L1_no_regime_shift=bool(L1),
                C_drift_pct_per_100yr=dC, N_drift_pct_per_100yr=dN, L2_no_drift=bool(L2), L3_minority_vs_majority_stock_diff=hys, new_verdict="pass" if (L1 and L2) else "FAIL")
R = {}
for k, (s, neq, nsp) in SITES.items():
    R[k] = {"N_eq": ncl(s, "eq"), "layer": lay(s)}
    if nsp: R[k]["N_sp"] = ncl(s, "sp")
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k, v in R.items():
    for st in ("N_eq", "N_sp"):
        if st in v: x = v[st]; print(k, st, "max|rN| %.3e  ORGNmax %.0f ulp32 %.2e tol_new %.2e (%.2f ulp)  old %s -> new %s" % (x["max_abs"], x["orgn_max"], x["ulp32"], x["tol_new"], x["ratio_to_ulp"], x["old_verdict"], x["new_verdict"]))
    y = v["layer"]; print(k, "layer: switches %d (old %s) counts %s modes %d->%d L1 %s | drift C %.3f%% N %.3f%% L2 %s | hysteresis %s | new %s" % (y["old_switches_last100"], y["old_verdict"], y["counts_in_window"], y["mode_first20"], y["mode_last20"], y["L1_no_regime_shift"], y["C_drift_pct_per_100yr"], y["N_drift_pct_per_100yr"], y["L2_no_drift"], y["L3_minority_vs_majority_stock_diff"], y["new_verdict"]))
