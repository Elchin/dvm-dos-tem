#!/usr/bin/env python3
"""§81 item 4 SPINCONV scoring (read-only): the eq stage continued for 500 yr (binR81, TEM_EQ_FROM_RESTART=1) from a copy of the end-of-eq restart of the A arm. Concatenated series = original eq (1000 yr) + extension (500 yr).
Before = last 100 yr of the original eq (yr 901-1000); after = last 100 yr of the extension (yr 1401-1500). Drift = |OLS slope * 100| / mean (% per 100 yr). L2/L1 gate as tol80_defs.md TOL-L (unchanged): L1 modal layer count first 20 = last 20 yr of the window,
L2 |drift| <= 0.5 % per 100 yr for total soil C (MINEC+SHLWC+DEEPC) and total soil N (ORGN+AVLN). Compared with the prediction of an81s0b (exponential fit on the original eq). usage: an81s.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
ARMS = {"F1_A": ("N2_T_R78_FA", "N2_T_R81_S_FA"), "INITA_A": ("N2_T_R79_IA", "N2_T_R81_S_IA"), "B6_A": ("N2_T_R79_BA", "N2_T_R81_S_BA")}
P = json.load(open(Path.home() / "tem-dev/hg_t2/dataN81/an81s0.json"))
def drift(x): t = np.arange(len(x)); s = np.polyfit(t, x, 1)[0]; return float(100 * s * 100 / np.mean(x))
def ser(site, v): return m.ysum(site, v, "eq")
R = {}
for k, (o, e) in ARMS.items():
    if not (Path.home() / f"tem-dev/hg_t2/sites2/{e}/output/MINEC_yearly_eq.nc").exists(): continue
    def full(v): return np.concatenate([ser(o, v), ser(e, v)])
    MIN = full("MINEC"); C = MIN + full("SHLWC") + full("DEEPC"); N = full("ORGN") + full("AVLN"); n0 = len(ser(o, "MINEC")); ne = len(ser(e, "MINEC"))
    dz = np.concatenate([m.rd(o, "LAYERDZ", "yearly", "eq"), m.rd(e, "LAYERDZ", "yearly", "eq")]); cnt = np.sum(np.isfinite(dz) & (dz > 0), axis=1)
    lt = np.concatenate([m.rd(o, "LAYERTYPE", "yearly", "eq"), m.rd(e, "LAYERTYPE", "yearly", "eq")]); sig = [tuple(np.nan_to_num(lt[i], nan=-9).astype(int)) for i in range(len(lt))]
    def win(a, b):
        sl = slice(a, b); c = cnt[sl]; mode = lambda x: int(np.bincount(x).argmax()); sw = int(sum(1 for i in range(a, b) if sig[i] != sig[i - 1] or cnt[i] != cnt[i - 1]))
        dC, dN, dM = abs(drift(C[sl])), abs(drift(N[sl])), abs(drift(MIN[sl])); L1 = mode(c[:20]) == mode(c[-20:]); L2 = dC <= 0.5 and dN <= 0.5
        return dict(years=[a + 1, b], MINEC_drift=drift(MIN[sl]), soilC_drift_abs=dC, soilN_drift_abs=dN, soilN_drift_signed=drift(N[sl]), L1=bool(L1), L2=bool(L2), gate="pass" if (L1 and L2) else "FAIL", switches=sw, counts=sorted(set(int(x) for x in c)), MINEC_mean=float(MIN[sl].mean()))
    blocks = [dict(years=[a + 1, a + 100], MINEC_drift=round(drift(MIN[a:a + 100]), 3), soilC=round(drift(C[a:a + 100]), 3), soilN=round(drift(N[a:a + 100]), 3)) for a in range(n0 + ne - 500, n0 + ne - 99, 100)]
    jump = dict(MINEC_first_ext_over_last_orig=float(MIN[n0] / MIN[n0 - 1] - 1), MINEC_step_last_orig=float(MIN[n0 - 1] - MIN[n0 - 2]), MINEC_step_first_ext=float(MIN[n0] - MIN[n0 - 1]), ORGN_rel_jump=float(ser(e, "ORGN")[0] / ser(o, "ORGN")[-1] - 1))
    pr = P[k.replace("_A", "_A")]
    R[k] = dict(ext_years=ne, before=win(n0 - 100, n0), after=win(n0 + ne - 100, n0 + ne), ext_blocks=blocks, continuity=jump, predicted_after_500_MINEC=pr["predicted_after_500"], tau_yr=pr["tau_yr"], extension_needed_for_0p5_yr=pr["extension_for_0p5_yr"])
    b, a = R[k]["before"], R[k]["after"]
    print(k, "MINEC drift before %.3f -> after %.3f %%/100yr (predicted %.2f); soilC %.3f -> %.3f; soilN %.3f -> %.3f | L1 %s L2 %s -> %s (before %s) | blocks %s | continuity %s" % (b["MINEC_drift"], a["MINEC_drift"], pr["predicted_after_500"], b["soilC_drift_abs"], a["soilC_drift_abs"], b["soilN_drift_abs"], a["soilN_drift_abs"], a["L1"], a["L2"], a["gate"], b["gate"], [x["MINEC_drift"] for x in blocks], jump))
json.dump(R, open(sys.argv[1], "w"), indent=1)
