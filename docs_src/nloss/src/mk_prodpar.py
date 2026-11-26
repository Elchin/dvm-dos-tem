#!/usr/bin/env python3
"""mk_prodpar.py SRC_PARAMS DEST_PARAMS : production-format (29f26b5d parameters/) copy where every CMT06 line whose
parameter name also exists in the production CMT06 block takes the value columns from SRC (Toolik run copy);
lines that exist only in SRC (CH4 / s2d / d2m / transport-capacity rows) are dropped. Other CMTs = production values.
Writes a name-level record (kept / dropped / prod-only) to DEST/prodpar_record.txt. Never touches repo parameters/."""
import re, subprocess, sys
from pathlib import Path
src, dst = Path(sys.argv[1]), Path(sys.argv[2]); dst.mkdir(parents=True, exist_ok=False)
W = Path.home() / "tem-dev/nloss/prod_wt"
def name(l):
    i = l.find("//")
    if i < 0: return None
    m = re.match(r"\s*([A-Za-z0-9_()]+)\s*:", l[i+2:])
    return m.group(1) if m else None
def block(L):
    s = e = None
    for i, l in enumerate(L):
        if l.startswith("// CMT"):
            if s is not None: e = i; break
            if l.startswith("// CMT06"): s = i
    return s, e
rec = []
for f in sorted(src.iterdir()):
    if not f.name.startswith("cmt_"):
        (dst / f.name).write_bytes(f.read_bytes()); continue
    P = subprocess.check_output(["git", "-C", str(W), "show", f"29f26b5d:parameters/{f.name}"]).decode().split("\n")
    S = f.read_text().split("\n")
    ps, pe = block(P); ss, se = block(S)
    sv = {name(l): l for l in S[ss:se] if name(l)}
    pn = [name(l) for l in P[ps:pe] if name(l)]
    for i in range(ps, pe):
        n = name(P[i])
        if n and n in sv:
            l = sv[n]; P[i] = l[:l.find("//")] + P[i][P[i].find("//"):]
    rec.append(f"{f.name}: dropped(src-only)={[n for n in sv if n not in pn]} prod-only={[n for n in pn if n not in sv]}")
    (dst / f.name).write_text("\n".join(P))
(dst / "prodpar_record.txt").write_text("\n".join(rec) + "\n"); print("\n".join(rec))
