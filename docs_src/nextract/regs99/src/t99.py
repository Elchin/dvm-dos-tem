#!/usr/bin/env python3
"""§99 item 1: T(5 cm) JJA/DJF/annual and ALD over yrs 201-300, gate-3 run (N2_T_R98_G_G3T) minus the gate-0 CK reference with TLAYER (N2_T_R99_K_CKT);
§79 bands: T5 pass <= 0.1 K, REVIEW 0.1-0.5, FAIL > 0.5; ALD pass <= 2 cm, REVIEW 2-5, FAIL > 5. Also checks the reference ALD/ORGN equal P0 (same config, gate 0).
usage: t99.py OUT.json"""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init")); import an78b as m
def band(x, p, r): x = abs(x); return "pass" if x <= p else ("REVIEW" if x <= r else "FAIL")
A, B = "N2_T_R98_G_G3T", "N2_T_R99_K_CKT"
ta, tb = m.thermal(A, "eq", 200, 300), m.thermal(B, "eq", 200, 300)
R = dict(gate3=A, ref=B)
for k in ("T005_JJA", "T005_DJF", "T005_ann", "T050_ann", "T100_ann"):
    d = ta[k] - tb[k]; R[k] = dict(gate3=ta[k], ref=tb[k], d=d, band=band(d, 0.1, 0.5))
d = 100 * (ta["ALD"] - tb["ALD"]); R["ALD"] = dict(gate3=ta["ALD"], ref=tb["ALD"], d_cm=d, band=band(d, 2, 5))
p0 = np.asarray(m.rd("N2_T_R91_P_P0", "ALD", "yearly", "eq"), float).reshape(-1); rb = np.asarray(m.rd(B, "ALD", "yearly", "eq"), float).reshape(-1)
o0 = np.asarray(m.rd("N2_T_R91_P_P0", "ORGN", "yearly", "eq"), float); ob = np.asarray(m.rd(B, "ORGN", "yearly", "eq"), float)
R["ref_equals_P0"] = dict(ALD=bool(p0.tobytes() == rb.tobytes()), ORGN=bool(o0.tobytes() == ob.tobytes()))
R["verdict_T5"] = "FAIL" if any(R[k]["band"] == "FAIL" for k in ("T005_JJA", "T005_DJF", "T005_ann")) else ("REVIEW" if any(R[k]["band"] == "REVIEW" for k in ("T005_JJA", "T005_DJF", "T005_ann")) else "pass")
print(json.dumps(R)); json.dump(R, open(sys.argv[1], "w"), indent=1)
