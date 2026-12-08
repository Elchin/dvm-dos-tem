#!/usr/bin/env python3
"""Create fresh run dirs (config + spec) for item 1 (start C:N pairs) and item 4 restart tests. Never touches sources.
usage: mk_sites.py  -> prints the jobs (one per line: NAME BIN RUNDIR ARGS...)"""
import json, re, shutil, sys
from pathlib import Path
P = Path.home() / "tem-dev/panarctic_ready"; R = P / "runs"
PU = P / "params_merged_85ebb030_UNSCALED/parameters"; PA = P / "params_merged_85ebb030_readingA/parameters"
def L(p):
    t = re.sub(r"//[^\n]*", "", Path(p).read_text()); t = re.sub(r",(\s*[}\]])", r"\1", t); return json.loads(t)
def spec(dst):
    rows = (P / "wt/config/output_spec.csv").read_text().splitlines(); out = [rows[0]]
    Y = {"ALD","AVLN","ORGN","SOC","SOMA","SOMPR","SOMCR","SOMRAWC","SHLWC","DEEPC","MINEC","GPP","NPP","RHSOM","RHDWD","DOCLOST",
         "VEGC","VEGNTOT","DEADC","DEADN","DWDC","DWDN","NETNMIN","NIMMOB","NINPUT","NLOST","BNF","BNF_VEG","NUPTAKEST","NUPTAKELAB",
         "LAYERDEPTH","LAYERDZ","LAYERTYPE","ROLB","CMTNUM"}
    LAY = {"AVLN","ORGN","SOC","SOMA","SOMPR","SOMCR","SOMRAWC","NETNMIN","NIMMOB","ROLB"}
    M = {"TLAYER","LAYERDEPTH","LAYERDZ"}
    for l in rows[1:]:
        f = l.split(",")
        if f[0] not in Y | M: continue
        if f[0] in Y and f[3] != "invalid": f[3] = "y"
        if f[0] in M and f[4] != "invalid": f[4] = "m"
        if f[0] in LAY and f[8] == "": f[8] = "l"
        out.append(",".join(f))
    (dst / "spec.csv").write_text("\n".join(out) + "\n")
def site(name, src_cfg, params, ms_extra=None, restart="", sp=False):
    d = R / name; assert not d.exists(), d
    (d / "output").mkdir(parents=True); spec(d)
    c = L(src_cfg); io = c["IO"]
    io["parameter_dir"] = str(params) + "/"; io["output_dir"] = str(d / "output") + "/"; io["restart_from"] = restart
    io["output_spec_file"] = str(d / "spec.csv"); io["output_monthly"] = 1
    for k in ("output_nc_eq", "output_nc_sp", "output_nc_tr", "output_nc_sc"): io[k] = 1 if k == ("output_nc_sp" if sp else "output_nc_eq") else 0
    c["model_settings"].update(ms_extra or {})
    for k in list(c["model_settings"]):
        if k.startswith("hg_"): assert c["model_settings"][k] in (0, False), (k, c["model_settings"][k])
    (d / "config.js").write_text(json.dumps(c, indent=2) + "\n"); return d
TLK = Path.home() / "tem-dev/hg_t2/sites2/NL_P01_S/config.js"
BOG = Path.home() / "tem-dev/wet-work/cmt31_nup/kit/template/config_W5b_ref_e2000_nsc_bnfaet.js"
B1 = P / "bins/binPR1"
what = sys.argv[1]
if what == "item1":
    for tag, pp in (("U", PU), ("A", PA)):
        d = site(f"I1_T06{tag}", TLK, pp); print(f"I1_T06{tag} {B1} {d} -p 10 -e 65")
        d = site(f"I1_B31{tag}", BOG, pp); print(f"I1_B31{tag} {B1} {d} -p 10 -e 65 --force-cmt 31")
elif what == "rst":   # sp-stage restart splits (eq cannot start from a restart; sp climate = iy%30, so splits at 30-yr multiples)
    src = R / "I1_T06A/output/restart-eq.nc"; base = R / "RSP_base"; base.mkdir(); shutil.copy2(src, base / "restart-eq.nc")
    for f in (0, 1):
        ms = {"restart_bgc_queue": f, "restart_growingttime": f}
        d = site(f"RSP_F{f}_C75", TLK, PA, ms, str(base / "restart-eq.nc"), sp=True); print(f"RSP_F{f}_C75 {B1} {d} -p 0 -e 0 -s 75")
        for a in (30, 60):
            d = site(f"RSP_F{f}_S{a}a", TLK, PA, ms, str(base / "restart-eq.nc"), sp=True); print(f"RSP_F{f}_S{a}a {B1} {d} -p 0 -e 0 -s {a}")
    d = site("RSP_PR0_C75", TLK, PA, {}, str(base / "restart-eq.nc"), sp=True); print(f"RSP_PR0_C75 {P/'bins/binPR0'} {d} -p 0 -e 0 -s 75")
elif what == "rst2":  # second legs: restart from a COPY of the first leg's restart-sp.nc
    for f in (0, 1):
        ms = {"restart_bgc_queue": f, "restart_growingttime": f}
        for a in (30, 60):
            leg1 = R / f"RSP_F{f}_S{a}a"; cp = R / f"RSP_F{f}_S{a}a_restart_copy"; cp.mkdir(); shutil.copy2(leg1 / "output/restart-sp.nc", cp / "restart-sp.nc")
            d = site(f"RSP_F{f}_S{a}b", TLK, PA, ms, str(cp / "restart-sp.nc"), sp=True); print(f"RSP_F{f}_S{a}b {B1} {d} -p 0 -e 0 -s {75-a}")
