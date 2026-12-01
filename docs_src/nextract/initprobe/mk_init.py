#!/usr/bin/env python3
"""Section 69 INITPROBE edit on a site's PARAMETER COPY (repo parameters/ untouched): usage mk_init.py SITE_NAME INITSOLN.
CMT06 initsoln 2206.0 -> INITSOLN in params/cmt_bgcsoil.txt (one match required). All else = section 62 F1."""
import re, sys, json
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; site, val = sys.argv[1], float(sys.argv[2]); f = S2 / f"N2_T_{site}/params/cmt_bgcsoil.txt"
L = f.read_text().splitlines(keepends=True); inb = False; hit = []
for i, l in enumerate(L):
    if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(r"^//\s*CMT06\b", l))
    if inb and re.search(r"//\s*initsoln\b", l):
        v, c = l.split("//", 1); old = float(v.split()[0]); assert abs(old - 2206.0) < 1e-9, old
        L[i] = f"{val:.1f}".ljust(len(v)) + "//" + c; hit.append((i + 1, old, val))
assert len(hit) == 1, hit; f.write_text("".join(L))
(S2 / f"N2_T_{site}/init_record.json").write_text(json.dumps({"initsoln": hit[0]}) + "\n"); print(site, hit[0])
