#!/usr/bin/env python3
"""Section 48 site prep (after mk_norg.py tlk made N2_T_CNV_A / N2_T_CNV_B as new copies of NL_P01_S):
(1) B only: CMT06 cnevena row -> all 0.0 in the site's PARAMETER COPY (repo parameters/ untouched);
(2) both: output-spec COPY (site spec.csv) gets per-PFT/per-part VEGC, VEGNSTR, NPP, NUPTAKEST, NRESORB, per-PFT GPP,
INNPP, RG, RM, NUPTAKELAB, INNUPTAKE, yearly EET/PET/VEGNLAB, layered NETNMIN + LAYERTYPE/DZ/DEPTH. Rows are taken
from prod_wt config/output_spec.csv (the binP29CS2 source). Writes cnv_record.json."""
import json, re, sys
from pathlib import Path
H = Path.home() / "tem-dev"; S2 = H / "hg_t2/sites2"
MASTER = {l.split(",")[0]: l.split(",") for l in (H / "nextract/prod_wt/config/output_spec.csv").read_text().splitlines()[1:] if l.strip()}
WANT = {"VEGC": "pc", "VEGNSTR": "pc", "NPP": "pc", "NUPTAKEST": "pc", "NRESORB": "pc", "GPP": "p", "INNPP": "p", "RG": "p", "RM": "p",
        "NUPTAKELAB": "p", "NUPTAKEORG": "p", "INNUPTAKE": "p", "EET": "", "PET": "", "VEGNLAB": "", "NETNMIN": "l",
        "LAYERTYPE": "", "LAYERDZ": "", "LAYERDEPTH": ""}
def spec(d):
    f = d / "spec.csv"; lines = f.read_text().splitlines(); hdr, rows = lines[0], {l.split(",")[0]: l.split(",") for l in lines[1:] if l.strip()}
    for k, how in WANT.items():
        r = list(rows.get(k, MASTER[k])); r += [""] * (11 - len(r)); r[3] = "y"; r[4] = ""
        for ch, i, tag in (("p", 6, "p"), ("c", 7, "c"), ("l", 8, "l")):
            if ch in how: assert MASTER[k][i] != "invalid", (k, i); r[i] = tag
        rows[k] = r
    f.write_text(hdr + "\n" + "\n".join(",".join(r) for r in rows.values()) + "\n"); return sorted(WANT)
def zero06(d):
    f = d / "params/cmt_bgcvegetation.txt"; L = f.read_text().splitlines(keepends=True); inb = False; hit = []
    for i, l in enumerate(L):
        if re.match(r"^//\s*CMT\d+", l): inb = bool(re.match(r"^//\s*CMT06\b", l))
        if inb and re.search(r"//\s*cnevena", l):
            v, c = l.split("//", 1); n = len(v.split()); old = v.split()
            L[i] = "".join(f"{'0.0':<13s}" for _ in range(n)) + "//" + c; hit.append((i + 1, old))
    assert len(hit) == 1, hit; f.write_text("".join(L)); return hit[0]
arm = sys.argv[1]; d = S2 / f"N2_T_{arm}"; rec = {"spec_rows_set": spec(d)}
if sys.argv[2] == "zero": ln, old = zero06(d); rec["cmt06_cnevena_zeroed"] = {"line": ln, "old": old}
(d / "cnv_record.json").write_text(json.dumps(rec) + "\n"); print(arm, rec)
