#!/bin/bash
# (v2 of prepMNPPT.sh: T0, T2D, T22 ran on binM1RND, a lineage WITHOUT the moss_dyn code, so moss_dyn was silently ignored; U0, U2D, U22 are run with the wt build bins/binWT76) MOSSNPP (section 76) thermal-sensitivity prep (answers "does moss_dyn add much over the fixed 1 cm at wet sedge"), no run. Fresh sp sites, copies of N2_T_MNPP_F1 (F1 sp restart, mode 0) without output:
#   N2_T_MNPP_U0   moss_dyn 0 (fixed 1 cm, reference)
#   N2_T_MNPP_U2D  moss_dyn 2, defaults (bulkden 25, cfrac 0.45, min 0.001 m): thickness from the moss PFT C (about 0.15 cm)
#   N2_T_MNPP_U22  moss_dyn 2 with moss_min_thick = moss_dmax = 0.02 m (fixed 2 cm, the CALM live-moss figure)
# Output spec adds ALD (y) and TLAYER monthly, TCLAYER yearly.
T=/home/ejafarov/tem-dev/hg_t2; cd $T
python3 - <<'PY'
import shutil, json, re, subprocess
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; srcn = S2 / "N2_T_MNPP_F1"
base = subprocess.check_output(["git", "-C", str(Path.home() / "tem-dev/base"), "show", "29f26b5d:config/output_spec.csv"]).decode().splitlines()
bys = {l.split(",")[0]: l.split(",") for l in base}
for nm, ms in [("U0", None), ("U2D", '"moss_dyn": 2,'), ("U22", '"moss_dyn": 2, "moss_min_thick": 0.02, "moss_dmax": 0.02,')]:
    dst = S2 / ("N2_T_MNPP_" + nm); assert not dst.exists()
    shutil.copytree(srcn, dst, ignore=shutil.ignore_patterns("output", "run.log", "mnpp_record.json")); (dst / "output").mkdir()
    c = dst / "config.js"; t = c.read_text().replace(str(srcn), str(dst)); assert str(srcn) + "/" not in t
    if ms:
        assert t.count('"moss_dyn": 0,') == 1; t = t.replace('"moss_dyn": 0,', ms)
    c.write_text(t)
    out = []; seen = set()
    for l in (dst / "spec.csv").read_text().splitlines():
        f = l.split(","); 
        if f[0] == "TLAYER": f[3] = "y"; f[4] = "m"
        out.append(",".join(f)); seen.add(f[0])
    for k in ("ALD", "TLAYER", "TCLAYER"):
        if k not in seen:
            bf = list(bys[k]); bf[3] = "y"; bf[4] = "m" if k == "TLAYER" else ""; out.append(",".join(bf))
    (dst / "spec.csv").write_text("\n".join(out) + "\n")
    (dst / "mnppt_record.json").write_text(json.dumps({"src": str(srcn), "model_settings_edit": ms}) + "\n"); print("made", dst.name, ms)
PY
echo PREPTDONE
