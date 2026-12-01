#!/usr/bin/env python3
"""§81 SPINCONV prediction from EXISTING eq output (0 runs): drift of MINEC, total soil C and total soil N in successive 100-yr blocks of the 1000-yr (F1, INITA) or 700-yr (B6) eq stage, and an exponential-decay fit of the MINEC drift
(drift_k = d0 exp(-(t_k - t_last)/tau), log-linear on blocks >= 300 yr) -> predicted drift of the last 100 yr after a +500 yr extension, and the extension needed for the L2 threshold 0.5 %/100 yr. usage: an81s0b.py OUT.json (v2: drift magnitudes; the stock is DEcreasing)"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
SITES = {"F1_A": "N2_T_R78_FA", "INITA_A": "N2_T_R79_IA", "B6_A": "N2_T_R79_BA", "F1_B": "N2_T_R78_FB", "INITA_B": "N2_T_R79_IB", "B6_B": "N2_T_R79_BB"}
def drift(x): t = np.arange(len(x)); return float(100 * (np.polyfit(t, x, 1)[0] * 100) / np.mean(x))
R = {}
for k, s in SITES.items():
    MIN = m.ysum(s, "MINEC", "eq"); C = MIN + m.ysum(s, "SHLWC", "eq") + m.ysum(s, "DEEPC", "eq"); N = m.ysum(s, "ORGN", "eq") + m.ysum(s, "AVLN", "eq"); n = len(MIN)
    starts = list(range(n - 100, 99, -100))[::-1]; blocks = [dict(first_yr=int(a) + 1, last_yr=int(a) + 100, MINEC=round(drift(MIN[a:a + 100]), 3), soilC=round(drift(C[a:a + 100]), 3), soilN=round(drift(N[a:a + 100]), 3)) for a in starts]
    t = np.array([b["first_yr"] + 49.5 for b in blocks]); d = np.abs(np.array([b["MINEC"] for b in blocks])); ok = (t >= 300) & (d > 0); sl, ic = np.polyfit(t[ok], np.log(d[ok]), 1); tau = -1 / sl if sl < 0 else float("inf")
    d_last = float(np.exp(ic + sl * t[-1])); R[k] = dict(blocks=blocks, tau_yr=float(tau), fitted_last_block_drift=d_last, predicted_after_500=float(d_last * np.exp(500 * sl)),
        extension_for_0p5_yr=(float(max(0.0, np.log(d_last / 0.5) / -sl)) if sl < 0 and d_last > 0.5 else 0.0), MINEC_mean=float(MIN[-100:].mean()), MINEC_first=float(MIN[0]), MINEC_last=float(MIN[-1]))
    print(k, "MINEC drift by 100-yr block:", [b["MINEC"] for b in blocks], "| soilC last", blocks[-1]["soilC"], "soilN last", blocks[-1]["soilN"], "| tau %.0f yr, fitted last %.2f, predicted after +500 yr %.2f, extension to 0.5 %%/100yr: %.0f yr" % (tau, d_last, R[k]["predicted_after_500"], R[k]["extension_for_0p5_yr"]))
json.dump(R, open(sys.argv[1], "w"), indent=1)
