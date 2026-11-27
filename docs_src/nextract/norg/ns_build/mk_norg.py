#!/usr/bin/env python3
"""NORG (section 42) arms: as src/nextract2/mk_ne2.py (new dirs, new restart copies only; originals read-only), with
model_settings values parsed as JSON literals or strings (n_org_param_file paths) and NORG outputs:
  prod ARM CASE [k=v..] -> cs_ne2/ARM/CASE
  tlk  ARM [k=v..]      -> sites2/N2_T_ARM   (+ yearly per-PFT NUPTAKEST/NUPTAKELAB/NUPTAKEORG)
  tlk2 ARM SRCRUN [k=v..] -> sites2/N2_T_ARM restarted from a NEW copy of sites2/SRCRUN/output/restart-sp.nc (+ NSTARVE sidecar)
  hg   ARM 'json'       -> sites2/N2_ARM_S + N2_ARM_C (+ NUPTAKEORG yearly per PFT)"""
import json, shutil, sys, subprocess
from pathlib import Path
H = Path.home() / "tem-dev"; T = H / "hg_t2"; S2 = T / "sites2"
ORGROW = "NUPTAKEORG,Organic N uptake by plants (NORG),g/m2/time,y,,invalid,p,invalid,invalid,double,"
def kv(a):
    o = {}
    for s in a:
        k, v = s.split("=", 1)
        try: o[k] = json.loads(v)
        except Exception: o[k] = v
    return o
def edit(cfg, ms):
    d = json.loads(cfg.read_text()); d["model_settings"].update(ms); cfg.write_text(json.dumps(d, indent=2) + "\n")
def tlk_dir(arm, ms):
    src = S2 / "NL_P01_S"; dst = S2 / f"N2_T_{arm}"; assert not dst.exists(), dst
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output", "run.log")); (dst / "output").mkdir()
    c = dst / "config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) + "/" not in t; c.write_text(t); edit(c, ms)
    spec = subprocess.check_output(["git", "-C", str(H / "base"), "show", "29f26b5d:config/output_spec.csv"]).decode().splitlines()
    have = {l.split(",")[0] for l in (dst / "spec.csv").read_text().splitlines()}; add = []
    for l in spec:
        f = l.split(",")
        if f[0] in ("NUPTAKEST", "NUPTAKELAB", "RHSOM", "NIMMOB") and f[0] not in have:
            f[3] = "y"; f[4] = ""
            if f[0] in ("NUPTAKEST", "NUPTAKELAB"): f[6] = "p"; f[7] = "" if f[0] == "NUPTAKEST" else f[7]
            add.append(",".join(f))
    add.append(ORGROW)
    with open(dst / "spec.csv", "a") as fh: fh.write("\n".join(add) + "\n")
    (dst / "n2_record.json").write_text(json.dumps({"src": str(src), "model_settings_added": ms, "spec_added": add}) + "\n")
    return dst
m = sys.argv[1]
if m == "prod":
    arm, case, ms = sys.argv[2], sys.argv[3], kv(sys.argv[4:])
    src = H / "regress/cs/prod" / case; dst = T / "cs_ne2" / arm / case; assert not dst.exists(), dst
    shutil.copytree(src, dst)
    if ms:
        for s in ("spinup", "main"): edit(dst / s / "config/config.js", ms)
    (dst / "n2_record.json").write_text(json.dumps({"src": str(src), "model_settings_added": ms}) + "\n")
elif m == "tlk":
    tlk_dir(sys.argv[2], kv(sys.argv[3:]))
elif m == "tlk2":
    arm, srcrun, ms = sys.argv[2], sys.argv[3], kv(sys.argv[4:])
    dst = tlk_dir(arm, ms); r = S2 / srcrun / "output/restart-sp.nc"; assert r.exists(), r
    k2 = dst / "restart_in/restart-k2.nc"; assert not k2.exists(); shutil.copy2(r, k2)   # NEW copy
    for sc in r.parent.glob("restart-sp.nc.nstarve_*"):
        shutil.copy2(sc, dst / "restart_in" / ("restart-k2.nc" + sc.name[len("restart-sp.nc"):]))
    c = dst / "config.js"; d = json.loads(c.read_text()); d["IO"]["restart_from"] = str(k2); c.write_text(json.dumps(d, indent=2) + "\n")
elif m == "hg":
    name, ov = sys.argv[2], json.loads(sys.argv[3]); P = T / "params_tc/ctl"
    for st, src in (("S", "TC_ctl_Bp"), ("C", "TC_ctl_Cp")):
        d = S2 / f"N2_{name}_{st}"; assert not d.exists(), d
        s0 = S2 / src; c = json.load(open(s0 / "config.js")); io = c["IO"]
        d.mkdir(); (d / "output").mkdir(); (d / "restart_in").mkdir(); shutil.copytree(P, d / "params"); shutil.copy2(s0 / "spec.csv", d / "spec.csv")
        with open(d / "spec.csv", "a") as fh: fh.write(ORGROW + "\n")
        rn = "restart-eq.nc" if st == "S" else "restart-sp.nc"
        io["parameter_dir"] = f"{d}/params/"; io["output_dir"] = f"{d}/output/"; io["output_spec_file"] = f"{d}/spec.csv"
        io["restart_from"] = f"{d}/restart_in/{rn}"
        if st == "S": io["output_nc_sp"] = 1; shutil.copy2(S2 / "TC_ctl_A/output/restart-eq.nc", d / "restart_in" / rn)
        for k, v in ov.items(): c["model_settings"][k] = v
        t = json.dumps(c, indent=2); assert str(s0) + "/" not in t; (d / "config.js").write_text(t)
print("made", sys.argv[1:])
