#!/usr/bin/env python3
"""Section 52 site prep (after mk_norg.py tlk made N2_T_CNN_A / N2_T_CNN_B as new copies of NL_P01_S): CMT06 cnevena
row -> all 0.0 in each site's PARAMETER COPY (as sections 48 B / 50; repo parameters/ untouched); output-spec COPY
with YEARLY-ONLY per-PFT/per-part VEGC, VEGNSTR, NPP, NRESORB, NUPTAKEST, per-PFT GPP, INNPP, NUPTAKELAB, NUPTAKEORG,
RG, RM, yearly VEGNLAB, EET, PET (no monthly files: section 50's monthly per-part files made the runs too slow)."""
import json, re, sys
from pathlib import Path
H = Path.home() / "tem-dev"; S2 = H / "hg_t2/sites2"
MASTER = {l.split(",")[0]: l.split(",") for l in (H / "nextract/prod_wt/config/output_spec.csv").read_text().splitlines()[1:] if l.strip()}
WANT = {"VEGC": "pc", "VEGNSTR": "pc", "NPP": "pc", "NRESORB": "pc", "VEGNLAB": "", "NUPTAKEST": "pc", "GPP": "p", "INNPP": "p",
        "NUPTAKELAB": "p", "NUPTAKEORG": "p", "RG": "p", "RM": "p", "EET": "", "PET": ""}
def spec(d):
    f = d / "spec.csv"; lines = f.read_text().splitlines(); hdr, rows = lines[0], {l.split(",")[0]: l.split(",") for l in lines[1:] if l.strip()}
    for k, how in WANT.items():
        r = list(rows.get(k, MASTER[k])); r += [""] * (11 - len(r)); r[3] = "y"
        if r[4] != "invalid": r[4] = ""
        for ch, i in (("p", 6), ("c", 7)):
            if ch in how: assert MASTER[k][i] != "invalid", (k, i); r[i] = ch
        rows[k] = r
    for k, r in rows.items(): assert r[4] in ("", "invalid"), (k, r[4])   # no monthly output at all
    f.write_text(hdr + "\n" + "\n".join(",".join(r) for r in rows.values()) + "\n"); return sorted(WANT)
def zero06(d):
    f = d / "params/cmt_bgcvegetation.txt"; L = f.read_text().splitlines(keepends=True); inb = False; hit = []
    for i, l in enumerate(L):
        if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(r"^//\s*CMT06\b", l))
        if inb and re.search(r"//\s*cnevena", l):
            v, c = l.split("//", 1); n = len(v.split()); old = v.split()
            L[i] = "".join(f"{'0.0':<13s}" for _ in range(n)) + "//" + c; hit.append((i + 1, old))
    assert len(hit) == 1, hit; f.write_text("".join(L)); return hit[0]
arm = sys.argv[1]; d = S2 / f"N2_T_{arm}"; ln, old = zero06(d)
rec = {"spec_rows_set": spec(d), "cmt06_cnevena_zeroed": {"line": ln, "old": old}}
(d / "cnn_record.json").write_text(json.dumps(rec) + "\n"); print(arm, rec)
