import re
from pathlib import Path
D = Path.home()/"tem-dev/panarctic_ready/params_merged_85ebb030_readingA_dedupTEST/parameters"
for f in ("cmt_calparbgc.txt", "cmt_bgcvegetation.txt"):
    L = (D/f).read_text().splitlines(keepends=True)
    hdr = []
    for i, l in enumerate(L):
        m = re.match(r"^/+ *CMT(\d\d)", l)
        if m: hdr.append((i, int(m.group(1))))
    seen, drop = set(), []
    for j, (i, c) in enumerate(hdr):
        end = hdr[j+1][0] if j+1 < len(hdr) else len(L)
        if c in seen: drop.append((i, end, c))
        seen.add(c)
    keep = [l for k, l in enumerate(L) if not any(a <= k < b for a, b, _ in drop)]
    (D/f).write_text("".join(keep)); print(f, "dropped later duplicate blocks (cmt, first line, end):", [(c, a+1, b) for a, b, c in drop])
