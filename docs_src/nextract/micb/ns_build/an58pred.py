#!/usr/bin/env python3
"""Section 58 helper: re-run the section 55 offline layered/mean-field models (an55.py, unchanged logic, read-only on existing outputs) and also evaluate the thaw-season
net min at micbnup x0.8 and x0.65 with states fixed (kappa -> s*kappa). Writes dataN2/an58pred.json ONLY (an55.json is not touched)."""
import os
s = open(os.path.expanduser("~/tem-dev/hg_t2/src/an55.py")).read()
a1 = 'out["net_limit_kn2_inf"] = float(total(kn2=1e9));'; a2 = 'net_limit_kn2_inf=float(total(kn2=1e9)),'; a3 = 'open(T + "dataN2/an55.json", "w")'
assert s.count(a1) == 1 and s.count(a2) == 1 and s.count(a3) == 1
s = s.replace(a1, 'out["pred_micb"] = {str(x): float(total(kap=KAP * x)) for x in (0.8, 0.65)}; out["base_total"] = float(total()); ' + a1)
s = s.replace(a2, 'pred_micb={str(x): float(total(kap=KAP * x)) for x in (0.8, 0.65)}, base_total=float(total()), ' + a2).replace(a3, 'open(T + "dataN2/an58pred.json", "w")')
exec(compile(s, "an55_patched", "exec"))
print("PRED")
for k in ("A", "B"):
    for v in ("uni", "avln", "mf_pot", "mf_col"):
        M = O[k][v]; print(k, v, "base %.3f" % M["base_total"], {x: round(y, 3) for x, y in M["pred_micb"].items()})
