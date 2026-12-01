#!/bin/bash
# MOSSNPP (section 76) prep v2: prepMNPP.sh made N2_T_MNPP_F1 and _IM correctly, but its cfall edit for _F1C matched the wrong block ("// cfall(0)" with a space does not occur in the CMT06 block, which has "//cfall(0)"), so F1C was moved to sites2/_aside/ and this script makes N2_T_MNPP_F1K (F1 sp copy; CMT06 cfall(0) feather and Sphag set to 0.17/12 in the params COPY; the CMT06 block is found by header and edited by line).
T=/home/ejafarov/tem-dev/hg_t2; cd $T
python3 - <<'PY'
import shutil, json, re, subprocess
from pathlib import Path
S2 = Path.home() / "tem-dev/hg_t2/sites2"; src = S2 / "N2_T_MNPP_F1"; dst = S2 / "N2_T_MNPP_F1K"
assert src.exists() and not dst.exists()
shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output", "run.log")); (dst / "output").mkdir()
c = dst / "config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) + "/" not in t; c.write_text(t)
p = dst / "params" / "cmt_calparbgc.txt"; L = p.read_text().split("\n")
i6 = [i for i, l in enumerate(L) if re.match(r"//\s*CMT06\s*//", l)]; assert len(i6) == 1, i6
nxt = [i for i in range(i6[0] + 1, len(L)) if L[i].startswith("//====")][0]
js = [i for i in range(i6[0], nxt) if re.search(r"//\s*cfall\(0\)", L[i])]; assert len(js) == 1, js
j = js[0]; v = L[j].split("//")[0].split(); assert len(v) == 10, v
rec = {"src": str(src), "line": j + 1, "cfall0_before": v[:7]}
v[5] = "0.014167"; v[6] = "0.014167"; rec["cfall0_after"] = v[:7]
L[j] = "   " + "   ".join(v) + " //cfall(0):leave (section 76 MNPP_F1K: feather and Sphag set to 0.17/12)"; p.write_text("\n".join(L))
(dst / "mnpp_record.json").write_text(json.dumps(rec) + "\n"); print("made", dst.name, rec)
PY
echo PREP2DONE
