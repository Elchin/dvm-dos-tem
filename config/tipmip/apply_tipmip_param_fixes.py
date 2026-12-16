#!/usr/bin/env python3
"""Make the TIPMIP-fixes parameter dir from a copy of parameters_tipmip_reburn (TEM-dev 2026-12-16).

usage: apply_tipmip_param_fixes.py SRC_PARAM_DIR DST_PARAM_DIR [--with-forb]

Edits (each asserted against the expected old value; SRC is never modified):
  cmt_dimvegetation.txt  CMT65 PFT0 sla 2.0200 -> 0.0202        (typo x100)
  cmt_dimvegetation.txt  CMT67 PFT0 sla 2.0200 -> 0.0202        (typo x100)
  OPT-IN ONLY (--with-forb; NOT part of the approved TIPMIP set, open item in the docs):
  cmt_dimvegetation.txt  CMT06 PFT3 / CMT55 PFT3 / CMT93 PFT2 sla 0.3546 -> 0.03546
  cmt_calparbgc.txt      CMT65 PFT0 cfall(0) 0.001729 -> 0.040000   (Elchin 2026-12-16; 0.064 collapsed 1 of 3 test cells)
  cmt_calparbgc.txt      CMT01 PFT3 (moss) cfall(0) 0.003753 -> 0.012500
The same edits are committed in parameters/ of this branch (except CMT65 cfall(0): parameters/ still has the earlier 0.064; this script is authoritative) (repo parameter files; the run dir also needs
the TIPMIP-specific cmt_firepar.txt etc., hence this script instead of using parameters/ directly).
"""
import re, shutil, sys, os

def edit(path, cmt, key, col, old, new):
    L = open(path).read().split("\n"); cur = None
    for i, l in enumerate(L):
        m = re.match(r"//\s*CMT(\d+)\b", l)
        if m: cur = int(m.group(1)); continue
        if cur == cmt and not l.startswith("//") and key in l.replace(" ", "") and "klai" not in l:
            body, sep, cmtxt = l.partition("//")
            toks = body.split()
            assert abs(float(toks[col]) - old) < 1e-12, (path, cmt, key, col, toks[col], old)
            pos = [mm.start() for mm in re.finditer(r"\S+", body)][col]
            L[i] = body[:pos] + new + body[pos + len(toks[col]):] + sep + cmtxt
            open(path, "w").write("\n".join(L)); return
    raise SystemExit("not found: CMT%d %s" % (cmt, key))

src, dst = sys.argv[1], sys.argv[2]
assert not os.path.exists(dst), dst + " exists"
shutil.copytree(src, dst)
dv = dst + "/cmt_dimvegetation.txt"; cp = dst + "/cmt_calparbgc.txt"
edit(dv, 65, "//sla", 0, 2.02, "0.0202"); edit(dv, 67, "//sla", 0, 2.02, "0.0202")
if "--with-forb" in sys.argv:
    edit(dv, 6, "//sla", 3, 0.3546, "0.03546"); edit(dv, 55, "//sla", 3, 0.3546, "0.03546"); edit(dv, 93, "//sla", 2, 0.3546, "0.03546")
edit(cp, 65, "//cfall(0)", 0, 0.001729, "0.040000"); edit(cp, 1, "//cfall(0)", 3, 0.003753, "0.012500")
print("wrote", dst)
