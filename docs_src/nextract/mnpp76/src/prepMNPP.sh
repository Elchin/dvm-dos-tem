#!/bin/bash
# MOSSNPP (section 76) prep, no run. Three fresh sp sites, copies of existing sp sites without output:
#   N2_T_MNPP_F1   <- N2_T_RBLD_S1   (F1, mode 0, the section 62 base)
#   N2_T_MNPP_IM   <- N2_T_INITM_P1S (INITM = mode 1, the base candidate)
#   N2_T_MNPP_F1C  <- N2_T_RBLD_S1 with the CMT06 moss cfall(0) of feather moss and Sphagnum set to 0.0141 (= 0.17 / 12 per month, the Hobbie and Chapin production:biomass ratio) in the COPY of cmt_calparbgc.txt
# Output spec (copy): GPP, INGPP, NPP, INNPP, RM, RG, VEGC, NUPTAKEST, NUPTAKELAB, LFVC with PFT (p) and compartments (c) where the spec allows it, monthly and yearly; plus MOSSDZ, SHLWDZ, LAYERDZ, LAYERTYPE, TCLAYER, TLAYER yearly.
T=/home/ejafarov/tem-dev/hg_t2; cd $T
python3 - <<'PY'
import shutil, sys, json, re
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"
pairs = [("MNPP_F1", "N2_T_RBLD_S1", False), ("MNPP_IM", "N2_T_INITM_P1S", False), ("MNPP_F1C", "N2_T_RBLD_S1", True)]
import subprocess
base = subprocess.check_output(["git", "-C", str(Path.home() / "tem-dev/base"), "show", "29f26b5d:config/output_spec.csv"]).decode().splitlines()
bys = {l.split(",")[0]: l.split(",") for l in base}
want = {"GPP", "INGPP", "NPP", "INNPP", "RM", "RG", "VEGC", "NUPTAKEST", "NUPTAKELAB", "LFVC"}
extra = {"MOSSDZ", "SHLWDZ", "LAYERDZ", "LAYERTYPE", "TCLAYER", "TLAYER"}
for nm, srcn, cf in pairs:
    src, dst = S2 / srcn, S2 / ("N2_T_" + nm)
    assert src.exists() and not dst.exists()
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output", "run.log")); (dst / "output").mkdir()
    c = dst / "config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) + "/" not in t; c.write_text(t)
    out = []; seen = set()
    for l in (dst / "spec.csv").read_text().splitlines():
        f = l.split(",")
        if f[0] in want:
            bf = bys[f[0]]; f[3] = "y"; f[4] = "m"
            f[6] = "p" if bf[6] != "invalid" else "invalid"; f[7] = "c" if bf[7] != "invalid" else "invalid"
        out.append(",".join(f)); seen.add(f[0])
    for k in sorted((want | extra) - seen):
        bf = list(bys[k]); bf[3] = "y"; bf[4] = "m" if k in want else ""
        if k in want:
            bf[6] = "p" if bf[6] != "invalid" else "invalid"; bf[7] = "c" if bf[7] != "invalid" else "invalid"
        out.append(",".join(bf))
    (dst / "spec.csv").write_text("\n".join(out) + "\n")
    rec = {"src": str(src), "cfall_changed": cf}
    if cf:
        p = dst / "params" / "cmt_calparbgc.txt"; L = p.read_text().split("\n"); i6 = [i for i, l in enumerate(L) if re.match(r"//\s*CMT06", l)]
        assert len(i6) == 1, i6
        j = [i for i in range(i6[0], len(L)) if "// cfall(0)" in L[i]][0]
        v = L[j].split("//")[0].split(); assert len(v) >= 10, v
        rec["cfall0_before"] = v[:7]; v[5] = "0.014167"; v[6] = "0.014167"; rec["cfall0_after"] = v[:7]
        L[j] = "   " + "   ".join(v) + "  // cfall(0): (section 76 MNPP_F1C: feather and Sphag set to 0.17/12)"; p.write_text("\n".join(L))
    (dst / "mnpp_record.json").write_text(json.dumps(rec) + "\n"); print("made", dst.name, rec)
PY
echo PREPDONE
