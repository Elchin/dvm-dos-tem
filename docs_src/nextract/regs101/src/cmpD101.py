#!/usr/bin/env python3
"""§101 item 2: compare two HAND101 dumps (in-process state at the start of year K vs state after the restart hand-over at year 0).
Words (8 bytes) that differ are attributed to the deepest indexed member; pointer / container members are flagged. usage: cmpD101.py PREFIX_A PREFIX_B [OUT.json]"""
import sys, json, struct
from collections import OrderedDict
def load(p):
    B, M = OrderedDict(), {}; nl = None
    for l in open(p + ".idx"):
        s = l.split()
        if s[0] == "B": B[s[1]] = (int(s[2]), int(s[3]))
        elif s[0] == "M": M.setdefault(s[1], []).append((int(s[3]), int(s[4]), s[2]))
        elif s[0] == "NLAYER": nl = int(s[1])
    return B, M, open(p + ".bin", "rb").read(), nl
PTR = ("nextl", "prevl", "cd", "edall", "bdall", "md", "fd", "tkdata", "que", "hg_rec", "climate", "chtlu", "restartdata", "vegintegrator", "solintegrator", "deque")
A, Bd = load(sys.argv[1]), load(sys.argv[2]); out = OrderedDict()
print("layers", A[3], Bd[3])
for blk, (oa, n) in A[0].items():
    if blk not in Bd[0]: print("block missing", blk); continue
    ob, nb = Bd[0][blk]; ba, bb = A[2][oa:oa + n], Bd[2][ob:ob + nb]
    mem = A[1].get("LAYER" if blk.startswith("LAYER") else blk, [])
    for w in range(0, min(n, nb) - 7, 8):
        if ba[w:w + 8] == bb[w:w + 8]: continue
        cand = [m for m in mem if m[0] <= w < m[0] + m[1]]; m = min(cand, key=lambda x: x[1]) if cand else None
        name = blk + ":" + (m[2] if m else "?(unindexed@%d)" % w)
        va, vb = struct.unpack("d", ba[w:w + 8])[0], struct.unpack("d", bb[w:w + 8])[0]
        e = out.setdefault(name, dict(n=0, first_word=(w - m[0]) // 8 if m else 0, a=va, b=vb, ptr=any(k in name for k in PTR)))
        e["n"] += 1
for k, e in out.items(): print("%-60s words %4d first@%d  A %.10g  B %.10g %s" % (k, e["n"], e["first_word"], e["a"], e["b"], "[ptr/container?]" if e["ptr"] else ""))
if len(sys.argv) > 3: json.dump(out, open(sys.argv[3], "w"), indent=1)
