#!/usr/bin/env python3
"""NEXTRACT (TDDD-27 follow-up, Elchin 2026-11-26 ~7:20 PM ET): production-impact arms of the N extraction /
give-up path, on COPIES, with the production binary 29f26b5d (bins/bin_base, md5 452bcca8) and only EXISTING
default-off switches: soil_giveup_diag (stderr/CSV only), n_extract_limiter (G1), soil_giveup_retry (G2).
Never touches the regress case set, production worktrees or restart files (new copies only).
usage: mk_nx.py prod ARM CASE [k=v ...]   -> cs_nx/ARM/CASE (copy of regress/cs/prod/CASE, model_settings edited)
       mk_nx.py tlk  ARM [k=v ...]        -> sites2/NX_T_ARM (copy of sites2/NL_P01_S without output, new restart copy)"""
import json, shutil, sys, subprocess
from pathlib import Path
H = Path.home() / "tem-dev"; T = H / "hg_t2"
def kv(a):
    o = {}
    for s in a:
        k, v = s.split("="); o[k] = float(v) if "." in v else int(v)
    return o
def edit(cfg, ms):
    d = json.loads(cfg.read_text()); d["model_settings"].update(ms); cfg.write_text(json.dumps(d, indent=2) + "\n")
mode = sys.argv[1]
if mode == "prod":
    arm, case, ms = sys.argv[2], sys.argv[3], kv(sys.argv[4:])
    src = H / "regress/cs/prod" / case; dst = T / "cs_nx" / arm / case
    assert not dst.exists(), dst
    shutil.copytree(src, dst)
    for s in ("spinup", "main"): edit(dst / s / "config/config.js", ms)
    (dst / "nx_record.json").write_text(json.dumps({"src": str(src), "model_settings_added": ms}) + "\n")
    print(dst)
elif mode == "tlk":
    arm, ms = sys.argv[2], kv(sys.argv[3:])
    src = T / "sites2/NL_P01_S"; dst = T / "sites2" / f"NX_T_{arm}"
    assert not dst.exists(), dst
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output", "run.log"))
    (dst / "output").mkdir()
    c = dst / "config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) + "/" not in t; c.write_text(t)
    edit(c, ms)
    # extra yearly outputs (output only): plant N uptake, RH, immobilisation
    spec = subprocess.check_output(["git", "-C", str(H / "base"), "show", "29f26b5d:config/output_spec.csv"]).decode().splitlines()
    have = {l.split(",")[0] for l in (dst / "spec.csv").read_text().splitlines()}
    add = []
    for l in spec:
        f = l.split(",")
        if f[0] in ("NUPTAKEST", "NUPTAKELAB", "RHSOM", "NIMMOB") and f[0] not in have:
            f[3] = "y"; f[4] = ""; f[5] = "invalid" if f[5] == "invalid" else ""; add.append(",".join(f))
    with open(dst / "spec.csv", "a") as fh: fh.write("\n".join(add) + "\n")
    (dst / "nx_record.json").write_text(json.dumps({"src": str(src), "model_settings_added": ms, "spec_added": add}) + "\n")
    print(dst, add)
