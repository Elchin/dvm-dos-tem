#!/usr/bin/env python3
"""§116: derive prep116c.py (SRCSITE env), an116.py (an113 v2 with CKSITE / CMT / LAYERS env) and an102_s116.py (CKSITE / CMT env for bulk density) from the §113/§114 scripts."""
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/src/init"
def mk(src, dst, reps, head):
    t = (S / src).read_text()
    for a, b in reps:
        n = t.count(a); assert n >= 1, (src, a); t = t.replace(a, b)
    lines = t.split("\n"); lines.insert(1, head); assert not (S / dst).exists(); (S / dst).write_text("\n".join(lines)); print(dst, "ok")
mk("prep116.py", "prep116c.py", [('src = T / "N2_T_R89_C_K"', 'src = T / os.environ.get("SRCSITE", "N2_T_R89_C_K")')],
   '# §116c: = prep116.py with env SRCSITE (source site for config/params/norg/spec and restart; default N2_T_R89_C_K)')
O = '__import__("os").environ'
mk("an113.py", "an116.py", [('ck = rs("N2_T_R89_C_K")', 'ck = rs(%s.get("CKSITE", "N2_T_R89_C_K"))' % O),
    ('if cur == 6:', 'if cur == int(%s.get("CMT", "6")):' % O),
    ('[:, 1:4, 0, 0]', '[:, O0:O1, 0, 0]'), ('c[1:4]', 'c[O0:O1]'), ('n[1:4]', 'n[O0:O1]'), ('av[1:4]', 'av[O0:O1]'), ('c[4:7]', 'c[M0:M1]'), ('c[1:7]', 'c[O0:M1]'), ('n[1:7]', 'n[O0:M1]'),
    ('for i in range(3)]', 'for i in range(O1 - O0)]'), ('import sys, re, json, numpy as np, netCDF4 as nc', 'import sys, re, json, numpy as np, netCDF4 as nc, os\nO0, O1, M0, M1 = (int(v) for v in os.environ.get("LAYERS", "1,4,4,7").split(","))   # §116: organic idx O0..O1-1, mineral M0..M1-1')],
   '# §116: an113 v2 + env CKSITE (control/start site for N drift), CMT (calparbgc block), LAYERS "O0,O1,M0,M1" (default Toolik CMT06 1,4,4,7).')
mk("an102_s114.py", "an102_s116.py", [('(S / "N2_T_R89_C_K/params/cmt_envground.txt")', '(S / __import__("os").environ.get("CKSITE", "N2_T_R89_C_K") / "params/cmt_envground.txt")'),
    ('if cur == 6 and "bulkden" in l', 'if cur == int(__import__("os").environ.get("CMT", "6")) and "bulkden" in l')],
   '# §116: an102_s114 + env CKSITE / CMT for the bulk density used in the ug/g conversion (default CK, CMT06).')
