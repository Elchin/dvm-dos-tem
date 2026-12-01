#!/usr/bin/env python3
"""§82 item 3 scorer (read-only): F1 A eq chain = original eq (N2_T_R78_FA, 1000 yr) + §81 extension (N2_T_R81_S_FA, 500 yr) + §82 extension (N2_T_R82_F_FA, 310 yr) = 1810 eq yr. Drift = OLS slope x 100 / mean, % per 100 yr (L2 quantity of tol80_defs.md TOL-L: total soil C = MINEC+SHLWC+DEEPC, total soil N = ORGN+AVLN, both <= 0.5; L1 = modal layer count first 20 = last 20 yr).
usage: an82f.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
CH = ["N2_T_R78_FA", "N2_T_R81_S_FA", "N2_T_R82_F_FA"]
def drift(x): t = np.arange(len(x)); return float(100 * np.polyfit(t, x, 1)[0] * 100 / np.mean(x))
def full(v): return np.concatenate([m.ysum(s, v, "eq") for s in CH])
MIN = full("MINEC"); C = MIN + full("SHLWC") + full("DEEPC"); ORGN = full("ORGN"); AVLN = full("AVLN"); N = ORGN + AVLN
lens = [len(m.ysum(s, "MINEC", "eq")) for s in CH]; n = sum(lens)
dz = np.concatenate([m.rd(s, "LAYERDZ", "yearly", "eq") for s in CH]); cnt = np.sum(np.isfinite(dz) & (dz > 0), axis=1)
def win(a, b):
    sl = slice(a, b); c = cnt[sl]; mode = lambda x: int(np.bincount(x).argmax()); dC, dN = abs(drift(C[sl])), abs(drift(N[sl])); L1 = mode(c[:20]) == mode(c[-20:])
    return dict(years=[a + 1, b], MINEC=drift(MIN[sl]), soilC=drift(C[sl]), soilN=drift(N[sl]), ORGN=drift(ORGN[sl]), AVLN=drift(AVLN[sl]), L1=bool(L1), L2_C=bool(dC <= 0.5), L2_N=bool(dN <= 0.5), gate="pass" if (L1 and dC <= 0.5 and dN <= 0.5) else "FAIL", counts=sorted(set(int(x) for x in c)), MINEC_mean=float(MIN[sl].mean()))
R = dict(lens=lens, windows={f"y{a+1}-{a+100}": win(a, a + 100) for a in (900, 1400, 1500, 1600, 1700, n - 100)}, last100=win(n - 100, n))
j = lens[0] + lens[1]
R["continuity_join_1500"] = dict(MINEC_step_before=float(MIN[j - 1] - MIN[j - 2]), MINEC_step_after=float(MIN[j] - MIN[j - 1]), ORGN_rel_jump=float(ORGN[j] / ORGN[j - 1] - 1), AVLN_rel_jump=float(AVLN[j] / AVLN[j - 1] - 1))
# per-100-yr-block series over the whole extension for the exponential refit (soil C)
bl = [drift(C[a:a + 100]) for a in range(900, n - 99, 100)]; R["soilC_blocks_from_901"] = [round(x, 3) for x in bl]
R["MINEC_blocks_from_901"] = [round(drift(MIN[a:a + 100]), 3) for a in range(900, n - 99, 100)]; R["soilN_blocks_from_901"] = [round(drift(N[a:a + 100]), 3) for a in range(900, n - 99, 100)]
R["soilN_signed_last"] = float(drift(N[n - 100:])); R["AVLN_mean_last100"] = float(AVLN[n - 100:].mean()); R["ORGN_mean_last100"] = float(ORGN[n - 100:].mean())
json.dump(R, open(sys.argv[1], "w"), indent=1)
for k, v in R["windows"].items(): print(k, "MINEC %.3f soilC %.3f soilN %.3f (ORGN %.3f AVLN %.3f) L1 %s L2C %s L2N %s counts %s" % (v["MINEC"], v["soilC"], v["soilN"], v["ORGN"], v["AVLN"], v["L1"], v["L2_C"], v["L2_N"], v["counts"]))
print("last100", R["last100"]["gate"], "join", R["continuity_join_1500"], "blocksC", R["soilC_blocks_from_901"], "blocksN", R["soilN_blocks_from_901"])
