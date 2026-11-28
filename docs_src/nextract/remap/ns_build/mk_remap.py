#!/usr/bin/env python3
"""Section 60 REMAP site prep (derived from the section 58 mk_micb.py: no micbnup scaling; layered yearly SOM pools/ORGN/AVLN, layered monthly NETNMIN only, column monthly NIMMOB)
Original: Section 58 site prep (after mk_norg.py tlk made N2_T_MICB_x as new copies of NL_P01_S): in each site's PARAMETER COPY
(repo parameters/ untouched): CMT06 cnevena row -> 0.0 (as sections 48 B / 50 / 52 / 53 / 54) and CMT06 micbnup *= SCALE
(cmt_calparbgc.txt, only the CMT06 block). Output-spec COPY as section 54 (yearly per-PFT/part VEGC, VEGNSTR, NPP, NRESORB,
NUPTAKEST, per-PFT GPP, INNPP, NUPTAKELAB, NUPTAKEORG, RG, RM, yearly VEGNLAB, EET, PET, DEADC, DWDC, RHDWD, SOMRAWC, SOMA,
SOMPR, SOMCR; MONTHLY column RHSOM; MONTHLY LAYER-RESOLVED NETNMIN and NIMMOB (new in s58); with y+m set dvmdostem writes only the monthly file)."""
import json, re, sys
from pathlib import Path
H = Path.home() / "tem-dev"; S2 = H / "hg_t2/sites2"
MASTER = {l.split(",")[0]: l.split(",") for l in (H / "nextract/prod_wt/config/output_spec.csv").read_text().splitlines()[1:] if l.strip()}
WANT = {"VEGC": "pc", "VEGNSTR": "pc", "NPP": "pc", "NRESORB": "pc", "VEGNLAB": "", "NUPTAKEST": "pc", "GPP": "p", "INNPP": "p",
        "NUPTAKELAB": "p", "NUPTAKEORG": "p", "RG": "p", "RM": "p", "EET": "", "PET": "", "DEADC": "", "DWDC": "", "RHDWD": "",
        "SOMRAWC": "l", "SOMA": "l", "SOMPR": "l", "SOMCR": "l", "ORGN": "l", "AVLN": "l", "RHSOM": "m", "NETNMIN": "ml", "NIMMOB": "m"}
def spec(d):
    f = d / "spec.csv"; lines = f.read_text().splitlines(); hdr, rows = lines[0], {l.split(",")[0]: l.split(",") for l in lines[1:] if l.strip()}
    for k, how in WANT.items():
        r = list(rows.get(k, MASTER[k])); r += [""] * (11 - len(r)); r[3] = "y"
        if k in ("NIMMOB",): r[8] = ""
        if r[4] != "invalid": r[4] = "m" if "m" in how else ""
        for ch, i in (("p", 6), ("c", 7)):
            if ch in how: assert MASTER[k][i] != "invalid", (k, i); r[i] = ch
        if "l" in how: assert MASTER[k][8] != "invalid", k; r[8] = "layer"
        rows[k] = r
    for k, r in rows.items(): assert r[4] in ("", "invalid") or k in ("NETNMIN", "RHSOM", "NIMMOB"), (k, r[4])
    assert rows["RHSOM"][8] == "" and rows["NETNMIN"][8] == "layer" and rows["NIMMOB"][8] == "" and rows["ORGN"][8] == "layer" and rows["SOMA"][8] == "layer"
    f.write_text(hdr + "\n" + "\n".join(",".join(r) for r in rows.values()) + "\n"); return sorted(WANT)
def zero06(d):
    f = d / "params/cmt_bgcvegetation.txt"; L = f.read_text().splitlines(keepends=True); inb = False; hit = []
    for i, l in enumerate(L):
        if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(r"^//\s*CMT06\b", l))
        if inb and re.search(r"//\s*cnevena", l):
            v, c = l.split("//", 1); n = len(v.split()); old = v.split()
            L[i] = "".join(f"{'0.0':<13s}" for _ in range(n)) + "//" + c; hit.append((i + 1, old))
    assert len(hit) == 1, hit; f.write_text("".join(L)); return hit[0]
def scale_micb(d, sc):
    f = d / "params/cmt_calparbgc.txt"; L = f.read_text().splitlines(keepends=True); inb = False; hit = []
    for i, l in enumerate(L):
        if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(r"^//\s*CMT06\b", l))
        if inb and re.search(r"//\s*micbnup", l):
            v, c = l.split("//", 1); old = float(v.split()[0]); new = old * sc
            L[i] = f"{new:.8f}".ljust(len(v)) + "//" + c if abs(sc - 1) > 1e-12 else l; hit.append((i + 1, old, new))
    assert len(hit) == 1, hit; f.write_text("".join(L)); return hit[0]
arm, sc = sys.argv[1], float(sys.argv[2]); d = S2 / f"N2_T_{arm}"; ln, old = zero06(d); mln, mold, mnew = scale_micb(d, sc)
rec = {"spec_rows_set": spec(d), "cmt06_cnevena_zeroed": {"line": ln, "old": old}, "cmt06_micbnup": {"line": mln, "old": mold, "new": mnew, "scale": sc}}
(d / "micb_record.json").write_text(json.dumps(rec) + "\n"); print(arm, rec["cmt06_cnevena_zeroed"]["line"], rec["cmt06_micbnup"])
