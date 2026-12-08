import re, subprocess, sys
from pathlib import Path
P = Path.home()/"tem-dev/panarctic_ready"; SRC = P/"params_merged_85ebb030_readingA/parameters"; DST = P/"params_readingA_dedupKEEP2/parameters"
assert not DST.parent.exists(); DST.mkdir(parents=True)
import shutil
for f in SRC.iterdir(): shutil.copy2(f, DST/f.name)
HDR = re.compile(r"^/+ *CMT(\d\d)")
def blocks(lines):
    h = [(i, int(HDR.match(l).group(1))) for i, l in enumerate(lines) if HDR.match(l)]
    return [(c, a, (h[j+1][0] if j+1 < len(h) else len(lines))) for j, (a, c) in enumerate(h)]
def strip_sep(bl):
    bl = list(bl)
    while bl and re.match(r"^//=+\s*$", bl[-1]): bl.pop()
    return bl
prod = lambda f: subprocess.check_output(["git","-C",str(P/"wt"),"show","29f26b5d:parameters/"+f]).decode().splitlines(keepends=True)
ok = True
for f in ("cmt_calparbgc.txt", "cmt_bgcvegetation.txt"):
    L = (SRC/f).read_text().splitlines(keepends=True); B = blocks(L); drop = []
    for c in (75, 92, 93):
        occ = [b for b in B if b[0] == c]; assert len(occ) == 2, (f, c, len(occ)); drop.append(occ[0])
        print(f, "CMT%d DELETE lines %d-%d: %s" % (c, occ[0][1]+1, occ[0][2], L[occ[0][1]].strip()[:70]), "| KEEP line %d: %s" % (occ[1][1]+1, L[occ[1][1]].strip()[:60]))
    keep = [l for k, l in enumerate(L) if not any(a <= k < b for _, a, b in drop)]
    (DST/f).write_text("".join(keep))
    # verification
    K = (DST/f).read_text().splitlines(keepends=True); KB = blocks(K); PL = prod(f); PB = blocks(PL)
    from collections import Counter
    cnt = Counter(c for c, _, _ in KB); print(f, "duplicate ids after:", [c for c, n in cnt.items() if n > 1], "n_blocks", len(KB))
    for c in (75, 92, 93):
        kb = [b for b in KB if b[0] == c]; pb = [b for b in PB if b[0] == c]; assert len(kb) == 1 and len(pb) == 1
        a = strip_sep(K[kb[0][1]:kb[0][2]]); p = strip_sep(PL[pb[0][1]:pb[0][2]]); same = a == p
        print(f, "CMT%d kept block == production 29f26b5d (byte for byte, trailing separator lines ignored):" % c, same, "(%d lines)" % len(a))
        if not same:
            ok = False; import difflib; print("".join(list(difflib.unified_diff(p, a, "prod", "copy"))[:20]))
# all other files: duplicates + identical to reading A
for f in sorted(SRC.iterdir()):
    L = (DST/f.name).read_text().splitlines(); cnt = Counter(c for c, _, _ in blocks(L))
    d = [c for c, n in cnt.items() if n > 1]; ident = (DST/f.name).read_bytes() == f.read_bytes()
    print("%-22s blocks=%d dup_ids=%s identical_to_readingA=%s" % (f.name, len(cnt), d, ident))
# PFT name line vs dimvegetation
def pft(path, c, name_re):
    L = Path(path).read_text().splitlines(); B = blocks(L)
    for cc, a, b in B:
        if cc == c:
            for l in L[a+1:b]:
                if re.search(name_re, l): return l.split("//")[1].split() if l.startswith("//") else None
dv = lambda c: pft(DST/"cmt_dimvegetation.txt", c, r"Shrubs|Sphag|PFT3")
for f in ("cmt_calparbgc.txt", "cmt_bgcvegetation.txt"):
    for c in (75, 92, 93):
        L = (DST/f).read_text().splitlines(); B = [b for b in blocks(L) if b[0] == c][0]
        line = L[B[1]+1]; names = [w for w in line.lstrip("/ ").split("//")[0].split()][:10]
        ref = (DST/"cmt_dimvegetation.txt").read_text().splitlines(); RB = [b for b in blocks(ref) if b[0] == c][0]
        rline = ref[RB[1]+1]; rn = rline.lstrip("/ ").split("//")[0].split()[:10]
        print(f, "CMT%d PFT names" % c, names[:4], "dimveg", rn[:4], "match", names == rn)
print("ALLOK" if ok else "SOME_DIFF")
